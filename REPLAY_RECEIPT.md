# Replay receipt (v0.1.0-candidate)

Release replay, 1 December 2026, macOS arm64, fresh copy of the approved candidate, cwd = package root, commands as in
README.md (flags -I -B -O). Interpreters recorded inside the run: see ENVIRONMENT.txt.

| Script | Exit | Message | Output vs shipped |
|---|---|---|---|
| code/check_exact.py | 0 | ALL 873 EXACT CHECKS PASSED | results/exact.json byte-identical |
| code/check_analytic.py | 0 | ALL 84 ANALYTIC CHECKS PASSED | results/analytic.json byte-identical |
| code/check_tails.py | 0 | ALL 869 TAIL CHECKS PASSED | results/tails.json byte-identical |

Negative control: check_exact.py with the expected excess Brier loss changed from Q(169, 9700) to Q(170, 9700),
run under python -O: exit 1, "FAILED: excess Brier loss = 169/9700". An earlier internal replay (24 November 2026)
also detected a changed Student bound (1 + 0.9/nu in place of 1 + 1/nu) in check_tails.py under -O.

After the replay only the DOI line on the title page of manuscript.tex was added, the PDF was rebuilt (pdflatex
twice; 19 pages; text differs from the approved PDF only by the DOI line) and release records were written. Code and
results are byte-identical to the replayed candidate. GitHub CI (Linux) reruns the three scripts and the negative
control on every push.
