"""
roughification.py
=================

A small, dependency-light implementation of Roughification
(a.k.a. Rough Discretization / rank-based discretization) exactly as
defined by Slezak & Wroblewski:

    - Slezak D., Wroblewski J. "Rough Discretization of Gene Expression
      Data", ICHIT 2006.
    - Slezak D., Wroblewski J. "Roughfication of Numeric Decision Tables:
      The Case Study of Gene Expression Data", RSKT 2007.

--------------------------------------------------------------------------
THE METHOD (as short as I could explain it)
--------------------------------------------------------------------------
You start with a decision system  A = (U, A u {d})  where

    * U = {u1, ..., un}      -> the objects (rows / samples)
    * A = {a1, ..., am}      -> the conditional attributes (real-valued
                               columns, e.g. gene expression levels)
    * d                      -> the decision attribute (a discrete class
                               label, e.g. tumour type)

Roughification builds a NEW decision system  A* = (U*, A* u {d*})  where

    * U* = U x U             -> EVERY ordered pair of objects (x, y),
                               including the self-pairs (x, x).
                               So |U*| = |U|^2.
    * the attributes stay the same in number; only their values change
      from real numbers into symbolic strings:

          a*(x, y) = ">=a(x)"   if  a(y) >= a(x)
          a*(x, y) = "<a(x)"    if  a(y) <  a(x)

      i.e. the FIRST object x of the pair acts as the threshold/baseline
      and the SECOND object y is the value being compared to it.

    * d*(x, y) = d(y)        -> the decision of the pair is inherited from
                               the SECOND object y.

There are no tunable parameters: the result
is a deterministic function of the input table.

--------------------------------------------------------------------------
 THE FUNCTIONS
--------------------------------------------------------------------------
The roughfied table has |U|^2 rows. For a few-dozen-object microarray
dataset that is only a few thousand rows, but each row keeps ALL the
genes, so the table can still be hundreds of megabytes of text.

    * roughify(...)        -> returns the whole table as a pandas
                             DataFrame. Convenient and easy to look at,
                             but holds everything in memory. Use it for
                             the small worked example and for the capped
                             "preview" tables.

    * roughify_to_csv(...) -> streams the table to a CSV file one baseline
                             block (n rows) at a time, so memory stays
                             tiny no matter how many genes there are. Use
                             it for the full faithful exports.

    * binarize_csv(...)    -> a SEPARATE step. Reads a symbolic table made by
                             the two functions above and rewrites every cell as
                             1 (">=") or 0 ("<"). The threshold is dropped.

    * split_csv_by_key(...) -> another SEPARATE step. Cuts a roughfied table into
                             several smaller CSVs, routed by a key function: by the
                             first object of each pair, the second, or the decision.

roughify and roughify_to_csv share the SAME core generator
(`iter_roughified_blocks`), so the roughification logic lives in one place.
"""

from __future__ import annotations

import csv
import os
from typing import Callable, Dict, Iterable, Iterator, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

# symbols used in the symbolic values. default to the exact characters
# used in the papers ("u2265" is the >= sign); if a downstream tool dislikes
# unicode you can pass ge_symbol=">=" instead
GE = "≥"  # the >= character
LT = "<"


# ---------------------------------------------------------------------------
# Value formatting
# ---------------------------------------------------------------------------
def _format_value(v: float, decimals: Optional[int] = None) -> str:
    """Render a single threshold value as a clean string.

    * Integer-valued floats become integers:  3.0 -> "3"  (so the output of
      the four-object example matches the papers exactly: ">=3", not ">=3.0").
    * Otherwise we keep the value faithfully. `decimals=None` keeps FULL
      precision (recommended: two different baselines collapse to the same
      symbol only when their numeric values are genuinely equal). Passing an
      integer rounds the printed threshold for readability -- handy for
      display, but be aware aggressive rounding could merge baselines that
      were actually distinct.
    """
    f = float(v)
    if np.isnan(f):
        return "nan"
    if f.is_integer():
        return str(int(f))
    if decimals is None:
        return repr(f)  # round-trippable, no precision lost
    return f"{f:.{decimals}f}"


def _format_thresholds(row: np.ndarray, decimals: Optional[int]) -> np.ndarray:
    """Format one baseline object's values -> array of strings, shape (m,)."""
    return np.array([_format_value(v, decimals) for v in row], dtype=str)


def _decision_as_clean_array(d: Sequence) -> np.ndarray:
    """Return the decision column, cast to int when it is integer-valued.

    Class labels read from CSV often arrive as floats (1.0, 2.0, ...). We
    print them as plain ints (1, 2) to match the papers' "d* = 0/1/2" style,
    but leave genuinely non-integer / non-numeric labels untouched.
    """
    arr = np.asarray(d)
    if np.issubdtype(arr.dtype, np.number) and np.all(np.isfinite(arr)) and np.all(arr == np.floor(arr)):
        return arr.astype(np.int64)
    return arr


# ---------------------------------------------------------------------------
# Core: the block generator. The algorithm lives here; the public functions wrap it.
# ---------------------------------------------------------------------------
def iter_roughified_blocks(
    X: np.ndarray,
    d: Sequence,
    object_names: Optional[Sequence[str]] = None,
    decimals: Optional[int] = None,
    ge_symbol: str = GE,
    lt_symbol: str = LT,
) -> Iterator[Tuple[List[str], np.ndarray, np.ndarray]]:
    """Yield the roughfied table ONE BASELINE AT A TIME.

    For each baseline object x = X[i] we compare every object y = X[j]
    (j = 0..n-1) against it across all attributes at once (vectorised), and
    yield a "block" of n rows -- all the pairs (x_i, y_0), ..., (x_i, y_{n-1}).

    Yields, per baseline i:
        pairs   : list[str]   length n   e.g. ["(u1, u1)", "(u1, u2)", ...]
        symbols : np.ndarray  (n, m)     the symbolic a* values for this block
        dec     : np.ndarray  (n,)       d* values = d(y) for this block
    """
    X = np.asarray(X, dtype=float)
    n, m = X.shape

    if object_names is None:
        object_names = [f"u{i + 1}" for i in range(n)]
    if len(object_names) != n:
        raise ValueError(f"object_names has {len(object_names)} entries but X has {n} rows")

    dec_clean = _decision_as_clean_array(d)
    if len(dec_clean) != n:
        raise ValueError(f"decision has {len(dec_clean)} entries but X has {n} rows")

    for i in range(n):
        baseline = X[i]                         # shape (m,)  -> the thresholds a(x)
        ge_mask = X >= baseline                 # shape (n, m) bool: is a(y) >= a(x)?
        thr = _format_thresholds(baseline, decimals)        # (m,) strings
        ge_sym = np.char.add(ge_symbol, thr)                # (m,)  e.g. ">=3"
        lt_sym = np.char.add(lt_symbol, thr)                # (m,)  e.g. "<3"
        # Pick ">=thr" where a(y) >= a(x), else "<thr". Broadcasts (m,) over rows.
        symbols = np.where(ge_mask, ge_sym, lt_sym)         # (n, m) strings
        pairs = [f"({object_names[i]}, {object_names[j]})" for j in range(n)]
        # d*(x_i, y_j) = d(y_j)  -> the WHOLE decision column, unchanged.
        yield pairs, symbols, dec_clean


# ---------------------------------------------------------------------------
# Public function 1: in-memory DataFrame  (small / preview tables)
# ---------------------------------------------------------------------------
def roughify(
    X,
    d,
    object_names: Optional[Sequence[str]] = None,
    attr_names: Optional[Sequence[str]] = None,
    decimals: Optional[int] = None,
    ge_symbol: str = GE,
    lt_symbol: str = LT,
) -> pd.DataFrame:
    """Roughify a decision table and return the whole result as a DataFrame.

    Parameters
    ----------
    X            : (n, m) array-like of real numbers (conditional attributes).
    d            : length-n array-like of class labels (the decision).
    object_names : optional names for the n objects (default u1..un).
    attr_names   : optional names for the m attributes (default a1..am). The
                   output columns are these names with a "*" appended.
    decimals     : threshold rounding for display (None = full precision).

    Returns
    -------
    DataFrame with columns:  Pair | <attr1>* | <attr2>* | ... | d*
    and n*n rows (one per ordered object pair).
    """
    X = np.asarray(X, dtype=float)
    n, m = X.shape
    if attr_names is None:
        attr_names = [f"a{j + 1}" for j in range(m)]
    star_names = [f"{a}*" for a in attr_names]

    all_pairs: List[str] = []
    all_symbol_blocks: List[np.ndarray] = []
    all_dec: List[np.ndarray] = []
    for pairs, symbols, dec in iter_roughified_blocks(
        X, d, object_names, decimals, ge_symbol, lt_symbol
    ):
        all_pairs.extend(pairs)
        all_symbol_blocks.append(symbols)
        all_dec.append(dec)

    symbol_matrix = np.vstack(all_symbol_blocks)          # (n*n, m)
    out = pd.DataFrame(symbol_matrix, columns=star_names)
    out.insert(0, "Pair", all_pairs)
    out["d*"] = np.concatenate(all_dec)
    return out


# ---------------------------------------------------------------------------
# Public function 2: stream to CSV  (full faithful exports, any size)
# ---------------------------------------------------------------------------
def roughify_to_csv(
    X,
    d,
    out_path: str,
    object_names: Optional[Sequence[str]] = None,
    attr_names: Optional[Sequence[str]] = None,
    decimals: Optional[int] = None,
    ge_symbol: str = GE,
    lt_symbol: str = LT,
    encoding: str = "utf-8",
) -> Tuple[int, int]:
    """Roughify and write straight to a CSV, holding only one block in memory.

    Same maths as :func:`roughify`, but the table is never fully materialised:
    each baseline's n rows are written and discarded, so the full-size exports
    stay cheap on memory regardless of the gene count.

    Returns (rows_written, columns_written) where columns counts Pair + genes + d*.
    """
    X = np.asarray(X, dtype=float)
    n, m = X.shape
    if attr_names is None:
        attr_names = [f"a{j + 1}" for j in range(m)]
    star_names = [f"{a}*" for a in attr_names]
    header = ["Pair", *star_names, "d*"]

    rows_written = 0
    with open(out_path, "w", newline="", encoding=encoding) as fh:
        writer = csv.writer(fh)
        writer.writerow(header)
        for pairs, symbols, dec in iter_roughified_blocks(
            X, d, object_names, decimals, ge_symbol, lt_symbol
        ):
            # Assemble this block's rows: [pair, sym_1, ..., sym_m, d*]
            for r in range(symbols.shape[0]):
                writer.writerow([pairs[r], *symbols[r].tolist(), dec[r]])
                rows_written += 1
    return rows_written, len(header)


# ---------------------------------------------------------------------------
# Binarisation: a separate post-processing step (symbolic table -> 1/0 table)
# ---------------------------------------------------------------------------
# These do NOT re-run roughification. They take a table that already exists
# (the symbolic ">=a(x)" / "<a(x)" output) and re-encode each gene cell as
# 1 ("was >=") or 0 ("was <"). The Pair and d* columns pass through untouched.
# Dropping the threshold makes the table smaller and purely numeric; the cost
# is that ">=3" and ">=4" both collapse to 1, so as a flat table it is coarser
# than the symbolic version (different baselines are no longer distinguished).
def binarize_dataframe(df: pd.DataFrame, ge_symbol: str = GE) -> pd.DataFrame:
    """Re-encode a symbolic roughfied DataFrame to 1/0.

    Every column except "Pair" and "d*" is treated as a gene column: a cell
    becomes 1 if its symbol starts with ge_symbol (">="), else 0.
    """
    out = df.copy()
    passthrough = {"Pair", "d*"}
    gene_cols = [c for c in df.columns if c not in passthrough]
    for c in gene_cols:
        out[c] = df[c].astype(str).str.startswith(ge_symbol).astype(np.int8)
    return out


def binarize_csv(in_path: str, out_path: str, ge_symbol: str = GE,
                 encoding: str = "utf-8") -> int:
    """Stream a symbolic roughfied CSV into a 1/0 CSV (memory-safe for any size).

    The first column (Pair) and the last column (d*) are copied as-is; every
    column in between is a gene cell, written as 1 if it starts with ge_symbol
    (">="), else 0. Returns the number of data rows written.
    """
    rows = 0
    with open(in_path, newline="", encoding=encoding) as fin, \
            open(out_path, "w", newline="", encoding=encoding) as fout:
        reader = csv.reader(fin)
        writer = csv.writer(fout)
        writer.writerow(next(reader))                       # header, unchanged
        for row in reader:
            genes = ["1" if cell.startswith(ge_symbol) else "0" for cell in row[1:-1]]
            writer.writerow([row[0], *genes, row[-1]])
            rows += 1
    return rows


# ---------------------------------------------------------------------------
# Splitting: cut one roughfied table into several smaller ones
# ---------------------------------------------------------------------------
def split_csv_by_key(in_path: str, out_dir: str,
                     key_fn: Callable[[List[str]], str],
                     encoding: str = "utf-8") -> Dict[str, int]:
    """Split a roughfied CSV into several CSVs, routed by a key function.

    For each data row, ``key_fn(row)`` returns a label, and the row is appended to
    ``<out_dir>/<label>.csv``. The header line is copied to every output file. The
    input is streamed one row at a time, so this handles the full tables without
    loading them into memory. The different "separation methods" are just
    different key functions (by first object, by second object, by decision).

    Returns a dict {label: number_of_rows_written}.
    """
    os.makedirs(out_dir, exist_ok=True)
    handles: Dict[str, "object"] = {}
    writers: Dict[str, "object"] = {}
    counts: Dict[str, int] = {}
    try:
        with open(in_path, newline="", encoding=encoding) as fin:
            reader = csv.reader(fin)
            header = next(reader)
            for row in reader:
                label = key_fn(row)
                if label not in writers:
                    fh = open(os.path.join(out_dir, f"{label}.csv"), "w",
                              newline="", encoding=encoding)
                    handles[label] = fh
                    writers[label] = csv.writer(fh)
                    writers[label].writerow(header)
                    counts[label] = 0
                writers[label].writerow(row)
                counts[label] += 1
    finally:
        for fh in handles.values():
            fh.close()
    return counts


# ---------------------------------------------------------------------------
# Convenience: load the microarray "inputs / outputs" CSV pair
# ---------------------------------------------------------------------------
def load_xy(inputs_path: str, outputs_path: str) -> Tuple[pd.DataFrame, pd.Series]:
    """Load an (inputs, outputs) CSV pair from this repository.

    IMPORTANT: these CSV files have NO header row -- every line is data.
    We therefore pass header=None so the first sample is not mistaken for
    column names. Genes get default integer column labels 0..m-1.
    """
    X = pd.read_csv(inputs_path, header=None)
    d = pd.read_csv(outputs_path, header=None).iloc[:, 0]
    if len(X) != len(d):
        raise ValueError(f"inputs has {len(X)} rows but outputs has {len(d)} rows")
    return X, d


def roughfied_shape(n: int, m: int) -> Tuple[int, int]:
    """Shape the roughfied table will have: (n*n rows, m+2 columns)."""
    return n * n, m + 2
