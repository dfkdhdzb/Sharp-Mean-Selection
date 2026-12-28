# Sharp Mean Selection by Adjacent Rounding

**Mingyuan Gao** · Version 3.0 · Research preprint

[Read the paper (PDF, 20 pages)](Sharp-Mean-Selection.pdf) · [LaTeX source](Sharp-Mean-Selection.tex) · [Version 2.0 on Zenodo](https://doi.org/10.5281/zenodo.25634121)

How well can the average of exactly $n$ selections with replacement approximate the mean of a finite multiset in $\mathbb{R}^d$? Theorem 1 gives the sharp squared error normalized by the variance for every positive dimension $d$ and budget $n$.

## What changed in version 3.0

The previous title was *Sharp Mean Selection for Every Dimension and Budget*. The sharp formula is unchanged. The proof now takes 20 pages, down from 35 in version 2.0.

- A piecewise quadratic bound treats all dimensions together, removing the split at dimension 25,000.
- The same quadratics give the upper bound and the examples attaining the sharp bound in the weighted formulation.
- Two moment theorems connect a distribution on the Boolean cube to a full-support distribution on fixed-size subsets. The resulting rigidity argument rules out a violation of the bound.

## Reading the proof

| Pages | Result | Role |
| --- | --- | --- |
| 1–3 | Theorem 1 and (B) | Reduce selection to rounding and give matching lower bounds. |
| 3–6 | Theorem 2 and (D) | Use full support to force rigidity. Preserve the kernel while varying the geometry. |
| 6–8 | Theorem 3 and (P0) | Reduce the desired inequality to junctions of consecutive quadratics. |
| 8–11 | (I), (T1) and (T2) | Condition on inclusion, remove one site and exclude the first small layers. |
| 11–16 | (T3)–(T11) | Move the radius at fixed marginals, then repeat the conditional comparison at a new price. |
| 16–17 | Section 6 | Use both outcomes of conditioning to bound the signed correction. |
| 17–18 | Theorem 4 | Realize a signed rank-one correction on the Boolean cube. |
| 19–20 | Theorem 5 and conclusion | Pass to a fixed-size layer and apply Theorem 2. |

Theorems 4 and 5 can be read independently of the price estimates. The final application begins on page 20.

## Related work and development

Building on [Xi Qin’s lower bounds for adjacent counts](https://zenodo.org/records/23590264), I conjectured the general formula and proved it for all sufficiently large dimensions, uniformly in the budget, before encountering [Qian Sun’s work](https://zenodo.org/records/25336624). Sun’s work subsequently motivated my study of exchange constraints.

## AI assistance and verification

I set the overall proof strategy and guided the development of the arguments. I used GPT-6.3 Astra and OpenAI Codex to help develop the proofs, check calculations and revise the manuscript. The paper is a research preprint awaiting independent review. The proofs have not been formalized in a proof assistant.

## Build the paper

With pdfLaTeX, the `jmlr` class and its dependencies installed, run these commands from the repository root.

~~~sh
pdflatex -halt-on-error Sharp-Mean-Selection.tex
pdflatex -halt-on-error Sharp-Mean-Selection.tex
~~~

The source is self-contained. The second pass resolves cross-references. No verification scripts are required to compile the paper.

## Citation and earlier versions

Gao, Mingyuan. *Sharp Mean Selection by Adjacent Rounding*. Version 3.0, research preprint.

The DOI for [version 2.0](https://doi.org/10.5281/zenodo.25634121) identifies the earlier 35-page preprint. The [first preprint](https://doi.org/10.5281/zenodo.25588802) and its [verification software](https://doi.org/10.5281/zenodo.25589656) are archived separately.

## License

The [paper](Sharp-Mean-Selection.pdf) and [LaTeX source](Sharp-Mean-Selection.tex) are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [LICENSE](LICENSE).
