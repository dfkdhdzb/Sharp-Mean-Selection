# Sharp Mean Selection for Every Dimension and Budget

**Mingyuan Gao** · [ustc3919@mail.ustc.edu.cn](mailto:ustc3919@mail.ustc.edu.cn) · [Preprint DOI: 10.5281/zenodo.25588802](https://doi.org/10.5281/zenodo.25588802)

[Read the paper](Sharp-Mean-Selection.pdf) · [LaTeX source](Sharp-Mean-Selection.tex) · [Verification scripts](certificates/) · [Run log](certificates/verification.log)

How well can a teacher convey the mean of a finite data set by choosing exactly *n* examples, allowing repetitions? The paper gives a sharp worst-case loss ratio for every dimension and budget. Its proof combines analytic arguments with nine finite computations.

## Independent discovery

Building on [Xi Qin](https://zenodo.org/records/23590264)’s lower bounds for adjacent counts, I conjectured the general formula in Theorem 1 and proved it for all sufficiently large dimensions, uniformly in the budget. Both the conjecture and the proof were independent of [Qian Sun](https://zenodo.org/records/25336624)’s work, which I first encountered in a subsequent literature search. My proof differs from Sun’s. The key to lowering the dimension threshold to 25,000 in Theorem 4 is a refinement of the moment method I developed in my original proof.

## AI assistance and verification

I set the overall proof strategy and guided the development of the arguments. I used GPT-6.3 Astra to help develop and complete all the main proofs. Page 7 of the [paper](Sharp-Mean-Selection.pdf#page=7) also describes how I used OpenAI Codex (GPT-6).

I asked several flagship AI models, including those from the GPT, Gemini, and DeepSeek families, to check the proofs independently, each at its highest available reasoning setting. Every model reported that the proofs passed its checks. The proofs have not yet been independently verified by a human or formalized in a proof assistant.

## Paper guide

| Pages | Contents |
| --- | --- |
| 1–6 | Main results and proof outline |
| 7 | AI usage and references |
| 8–37 | Appendices A–Q, including the script index on page 37 |
| 38–46 | Computational supplement, C01–C09 |

## Reproduce the computations

From the repository root, using Python 3.12 in a clean environment, run

~~~sh
cd certificates
python -m pip install -r requirements.txt
python -B -X utf8 verify.py
~~~

A complete successful run ends with `PASS 9 certificate checks`. The [verification guide](certificates/README.md) maps each script to its proof and explains how to run individual checks. The scripts verify the finite comparisons under the assumptions derived in the paper. They do not verify the analytic reductions or domain coverage.

## Compile the paper

Use pdfLaTeX with the jmlr class and its dependencies (tested with TeX Live 2023). Run the following from the repository root.

~~~sh
pdflatex -halt-on-error Sharp-Mean-Selection.tex
pdflatex -halt-on-error Sharp-Mean-Selection.tex
pdflatex -halt-on-error Sharp-Mean-Selection.tex
~~~

All three parts are in a single source file. No separate bibliography database, figures or data downloads are required.

## Licensing

The paper ([PDF](Sharp-Mean-Selection.pdf) and [LaTeX source](Sharp-Mean-Selection.tex)), including the computational supplement, is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The [verification code](certificates/) is licensed under the [MIT License](LICENSE).
