# Sharp Mean Selection | Computational supplement

Appendix Q of the paper links each comparison to the corresponding script.
Read pages 38–46 of [Sharp-Mean-Selection.pdf](../Sharp-Mean-Selection.pdf) for the proofs of the reductions, the parameter domains and the interval or coefficient tests.

## Replay

Run from this directory in a clean Python environment.

    python -m pip install -r requirements.txt
    python -B -X utf8 verify.py

Select by label as needed, e.g. python -B -X utf8 verify.py C02 C07.
Keep assertions enabled. Do not use -O, -OO or PYTHONOPTIMIZE.
The full run ends with PASS 9 certificate checks. A nonzero exit or an interrupted run does not verify a claim.

| ID | Appendix | Comparison | Script |
|---|---|---|---|
| C01 | D | Two long ranges | C01_verify_tails.py |
| C02 | E | Adjacent layer | C02_adjacent.py |
| C03 | F | Ordinary terminal branch | C03_ordinary.py |
| C04 | F | Frozen branch, k >= 4 | C04_terminal.py |
| C05 | G | Large-s switches | C05_kink_verify.py |
| C06 | G | Small-s switches | C06_switch.py |
| C07 | J | Positive anchor root | C07_audit_anchor.py |
| C08 | L–O | Grouping and contraction | C08_front_certificate.py |
| C09 | L, O, P | Support and separation | C09_audit_post25.py |

C04 uses a short analytic argument in the supplement for k = 2, 3.
The C09 comparison routine implements the two endpoint tests in Appendix O.
The last_layer routine uses the single Cauchy–Schwarz bound in Appendix P.
Shared mathematical modules are interval48.py and tail_certificate.py.
No external data files are needed.

The recorded run used Python 3.12.4 and SymPy 1.13.1. Timings may differ.
Decimal diagnostics in verification.log only display results. The mathematical
reductions and domain coverage remain part of the proof.
SHA256SUMS lists the SHA-256 digest of every other file in this folder.
