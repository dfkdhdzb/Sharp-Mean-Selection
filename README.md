# Sharp Mean Selection by Adjacent Rounding

Mingyuan Gao | GitHub v4 | Research preprint | 15 pages

[Read the paper](Sharp-Mean-Selection.pdf) | [LaTeX source](Sharp-Mean-Selection.tex) | [Author on GitHub](https://github.com/dfkdhdzb)

How closely can the average of exactly n selections with replacement approximate the mean of a finite multiset in Euclidean space? Theorem 1 gives the sharp squared error relative to population variance for every positive dimension and budget.

The proof uses adjacent rounding. Theorem 2 explains why a distribution with full support forces all exchanges to tie. The final argument on page 15 constructs such a distribution while preserving the pair probabilities.

## Versions

GitHub v4 and Zenodo v3 contain the same manuscript. The two platforms use separate version numbers. This revision shortens the earlier 18-page proof and adds internal links. AI assisted with manuscript preparation.

## Build

Run `pdflatex -halt-on-error Sharp-Mean-Selection.tex` three times with the JMLR class and its dependencies installed.

## Related work

- [Original COLT 2025 open problem](https://proceedings.mlr.press/v291/hanneke25e.html)
- [Earlier version by Mingyuan Gao](https://doi.org/10.5281/zenodo.25634121)
- [Parallel work by Qian Sun on the sharp bound](https://zenodo.org/records/25336624)

The manuscript and source are licensed under [CC BY 4.0](LICENSE).
