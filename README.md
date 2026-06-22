# Roughification of microarray data

Code and notebooks for turning two gene-expression datasets into roughfied
decision tables, following the rough discretization method of Ślęzak and
Wróblewski. This is the data-preparation part of a larger rough-set project. It
stops at producing the tables and does not yet do classification or reduct search.

## The method, briefly

Given a decision table with real-valued features and a discrete class,
roughification replaces the objects by all ordered pairs `(x, y)` and replaces
each numeric value by a symbol. For an attribute `a`, the pair `(x, y)` gets
`≥a(x)` when `a(y) ≥ a(x)` and `<a(x)` otherwise. The class of a pair is the class
of the second object, `d*(x, y) = d(y)`. So instead of `n` samples described by
absolute numbers, you get `n*n` pairs described by whether the second sample sits
above or below the first on each gene. There is nothing to tune. The papers it
comes from are in `theory/`.

## Layout

```
roughification.py                  the implementation
00_overview_and_validation.ipynb   the method explained and checked against the papers' example
01_khan_roughification.ipynb       the pipeline applied to Khan
02_shipp_roughification.ipynb      the pipeline applied to Shipp
microarray-data/                   the input CSVs (read only)
theory/                            the source PDFs
outputs/                           generated tables (not tracked; regenerate by running the notebooks)
```

Read `00` first, then `01` and `02`. Each notebook explains the steps as it goes.

## The datasets

Khan (2001), small round blue-cell tumours: 63 samples, 2308 genes, 4 classes.
This matches the datamicroarray `khan` dataset.

Shipp (2002), diffuse large B-cell lymphoma: the file here has 77 samples, 7129
genes, and two classes, 58 DLBCL and 19 follicular lymphoma (coded 1 and 2, with
the DLBCL block first). One thing worth flagging: although this repository's data
README says it is based on datamicroarray, datamicroarray's `shipp` set is a
different one (58 samples, 6817 genes, cured-vs-fatal outcome). The file used here
is the 77-sample DLBCL-vs-FL set from the same study, so it should be described
with those numbers rather than the datamicroarray figures.

Both datasets are a good fit for roughification: many more genes than samples,
continuous features, few enough samples for the pairwise expansion, a discrete
label, and no missing values. The notebooks check this explicitly.

## Outputs

For each dataset the notebooks write, under `outputs/<name>/`:

* `<name>_roughfied_full.csv`: the full table, all genes (Khan about 134 MB, Shipp about 261 MB)
* `<name>_roughfied_preview.csv`: the same rows but only the 20 most variable genes, small enough to open
* `<name>_attribute_summary.csv`: per-gene statistics
* `<name>_pairs_index.csv`: which sample pair and class each row corresponds to

The full tables are large, so they are kept out of git. Run the notebooks to
regenerate them.

## Running

Open the notebooks in PyCharm or Jupyter and run all cells. They only need numpy
and pandas. A short cell at the top of each notebook locates the project folder,
so the working directory does not matter.
