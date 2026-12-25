# Sharp Mean Selection for Every Dimension and Budget

**Mingyuan Gao** · [Email](mailto:ustc3919@mail.ustc.edu.cn) · Preprint, version 2.0 · December 25, 2026

[Read the paper (PDF, 35 pages)](Sharp-Mean-Selection.pdf) · [LaTeX source](Sharp-Mean-Selection.tex) · [Zenodo record](https://zenodo.org/records/25634121)

How well can a teacher convey the mean of a finite data set in Euclidean space by selecting exactly *n* examples, with repetitions allowed? We determine the sharp worst-case ratio of the minimum squared loss at the selected mean to the loss at the full mean. For every dimension and budget, the ratio is the maximum of at most *n* algebraic expressions.

## What changed in version 2.0

The main results are unchanged. Analytic arguments now replace the computer-assisted steps in the first version. The paper has been reduced from 46 to 35 pages. The proofs require no verification scripts or external computational certificates.

The [first preprint](https://doi.org/10.5281/zenodo.25588802) and its [verification software](https://doi.org/10.5281/zenodo.25589656) remain available for readers reproducing the earlier computations.

## Reading guide

| Pages | Sections | Topic |
| --- | --- | --- |
| 1–2 | 1 | Main results, candidate roots and sufficient conditions |
| 3–10 | 2–4 | Contact conditions, conditional deletion and interpolation for dimensions up to 25,000 |
| 11–17 | 5–6 | The harmonic bound and moment constructions |
| 18–29 | 7–10 | Grouping, concentration and the final fixed layer |
| 30–35 | Appendix A | Elementary inequalities and calculations |

Section 3.5 and Appendices A.1–A.4 give the variance comparison. Section 4.3 and Appendix A.5 derive the exact interpolation remainder and bound the cost of rounding. Appendix A.7 bounds the central group norms by convexity and concavity.

## Related work and development

Building on [Xi Qin’s lower bounds for adjacent counts](https://zenodo.org/records/23590264), I conjectured the general formula and proved it for all sufficiently large dimensions, uniformly in the budget, before encountering [Qian Sun’s work](https://zenodo.org/records/25336624). Sun’s work subsequently motivated my study of exchange constraints. The present paper derives the reduction and contact conditions in Sections 1–2 and treats the external anchor by conditional deletion in Section 3.

## AI assistance and verification

I set the overall proof strategy and guided the development of the arguments. I used GPT-6.3 Astra and OpenAI Codex to help develop the proofs, check calculations and revise the manuscript. The paper is a research preprint awaiting independent review. The proofs have not been formalized in a proof assistant.

## Compile the paper

With pdfLaTeX, the `jmlr` class and its dependencies installed, run these commands from the repository root.

~~~sh
pdflatex -halt-on-error Sharp-Mean-Selection.tex
pdflatex -halt-on-error Sharp-Mean-Selection.tex
~~~

The source is self-contained. The second pass resolves cross-references.

## Citation

Gao, Mingyuan (2026). *Sharp Mean Selection for Every Dimension and Budget* (Version 2.0). Zenodo. [https://doi.org/10.5281/zenodo.25634121](https://doi.org/10.5281/zenodo.25634121)

## License

The [paper](Sharp-Mean-Selection.pdf) and [LaTeX source](Sharp-Mean-Selection.tex) are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [LICENSE](LICENSE).
