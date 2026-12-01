# Fixed-weight pooling of calibrated binary forecasts: a tail-index threshold

*When can a weighted average of calibrated probabilities be the exact Bayesian posterior?*

Version 0.1.0-candidate, 1 December 2026. DOI [10.5281/zenodo.24723255](https://doi.org/10.5281/zenodo.24723255)
(all versions: [10.5281/zenodo.24723254](https://doi.org/10.5281/zenodo.24723254)). Author: Anonymous.
Release page: https://evidencepress.org/releases/fixed-weight-pooling-tail-index/

**Status: unrefereed research candidate.** The results are written proofs with computational checks. They were
checked by internal AI-assisted review, proof audits and replays only; see [REVIEW_SUMMARY.md](REVIEW_SUMMARY.md).
This is not peer review, independent reproduction or formal verification.

## What this is about

Several forecasters give a probability for the same yes/no event: rain tomorrow, an election, a loan default. Each
forecaster is *calibrated*: of all the times one of them says 70%, the event happens 70% of the time. A decision
maker wants one number. The usual recipe is a weighted average with fixed weights on some scale: plain
probabilities, log-odds or probit (normal quantiles). Written on a scale g, with prior probability π,

    g(Z) = a_1 g(X_1) + ... + a_m g(X_m) + β g(π),   a_i > 0,  β = 1 − (a_1 + ... + a_m) ≥ 0.

Can such a recipe ever be *exactly* right, that is, equal to what Bayes' rule gives from all the reports, when the
forecasters disagree?

**What was known.** A plain average of probabilities is never exactly right (Ranjan and Gneiting, 2010). Dawid,
DeGroot and Mortera (1995) conjectured that a fixed-weight rule of this kind without a constant term is exact only when
one forecaster is redundant, and that the forecasters and the prior can never all get positive weight. Gneiting and
Ranjan (2013) showed that weights above one can work and shared the belief for weights summing to one; Zhang (2026)
proved that version whenever only finitely many situations are possible. Weatherson (2026) built an infinite model in
which the right answer always lies between two disagreeing forecasts, but his weights change with the forecasts.

**What is new.**
1. Both conjectures fail once infinitely many situations are allowed: a hand-checkable example has forecasts
   1/2, 13/14, 97/98, ... (Section 3 of the paper).
2. When they fail is decided by how heavy-tailed the scale is, one number ν. On Student-t scales with ν degrees of
   freedom, and on Kaniadakis deformed log-odds scales with ν = 1/κ, an exact pool with disagreeing forecasters exists
   **if and only if a_1^ν + ... + a_m^ν > 1** (Theorem 1.1). With weights summing to one this means ν < 1. The familiar
   log-odds and probit scales are never exact.
3. The prior may keep some weight. At ν = 1/2, two equally weighted forecasters work while the prior gets less than
   half the weight, four while it gets less than three quarters, and large panels allow almost all of it.
4. For two forecasters with positive prior weight on a general scale, the lighter of the scale's two tails decides
   (Theorem 6.1).
5. On bounded scales an Osgood integral separates scales that force agreement from those that do not (Theorem 7.1),
   and an inequality limits how far nearly calibrated forecasters can disagree under a nearly exact pool (Theorem 7.2).
6. The prior cannot be read off a pooling rule: one smooth rule is compatible with every prior (Theorem 8.2).

**What is not claimed.** These are existence results. The information structures are constructed to fit the rule and
involve forecasts very close to 0 and 1, which is unavoidable when the prior has positive weight. They are not advice
for pooling a real panel. Open: general scales with zero prior weight, three or more forecasters with unequal tails,
and report densities for three or more forecasters.

## Contents

| Path | What it is |
|---|---|
| `manuscript.pdf`, `manuscript.tex` | The paper (19 pages; bibliography inline; Section 9 states the AI-use and status) |
| `code/check_exact.py` | Exact rational checks of Examples 3.1-3.2, Proposition 3.3 and Proposition 8.1 (standard library only) |
| `code/check_analytic.py` | High-precision checks of tail mass ratios and the Gaussian and smoothed constructions of Theorem 8.2 (mpmath, NumPy, SciPy) |
| `code/check_tails.py` | Tail curvature bounds, the one-tail cutoff inequality, Kaniadakis thresholds, the Theorem 7.2 constant and the numbers quoted in the text (mpmath) |
| `results/*.json` | Outputs of the three scripts |
| `refs.bib` | The bibliography as BibTeX |
| `AI_INDEX.md` | Machine-oriented map of claims, evidence and limits |
| `RESEARCH_GATES.json` | Prior-art, limitation and extension records |
| `REVIEW_SUMMARY.md` | Public summary of the internal checking, without scores |
| `REPLAY_RECEIPT.md`, `ENVIRONMENT.txt` | Release replay and environment |
| `MANIFEST.sha256` | SHA-256 of every file |

The computations are checks; no proof depends on them.

## Run the checks

From the package root (each takes seconds):

    uv run --python 3.12 python3 -I -B -O code/check_exact.py --output results/exact.json
    uv run --python 3.12 --with mpmath==1.3.0 --with numpy==2.3.5 --with scipy==1.17.0 python3 -I -B -O code/check_analytic.py --output results/analytic.json
    uv run --python 3.12 --with mpmath==1.3.0 python3 -I -B -O code/check_tails.py --output results/tails.json

Expected: exit 0 with "ALL 873 EXACT CHECKS PASSED", "ALL 84 ANALYTIC CHECKS PASSED" and "ALL 869 TAIL CHECKS PASSED",
and JSON files byte-identical to those shipped. Without uv: `python3 -m pip install -r requirements.txt`, then the
same `python3 -I -B -O ...` commands. The checks use explicit tests, not `assert`, so they stay active under `-O`.

## Licence and citation

Text, paper, results and records: CC0-1.0. Code: MIT. See [LICENSE.md](LICENSE.md) and [CITATION.cff](CITATION.cff).
Cite as: Anonymous (2026). *Fixed-weight pooling of calibrated binary forecasts: a tail-index threshold*, version
0.1.0-candidate. Zenodo. https://doi.org/10.5281/zenodo.24723255
