# AI index: Fixed-weight pooling of calibrated binary forecasts (v0.1.0-candidate)

Machine-oriented map of claims, evidence and limits. Human readers should start with [README.md](README.md) ("What
this is about") and the paper [manuscript.pdf](manuscript.pdf) (source [manuscript.tex](manuscript.tex); Section 1
states the problem, why it matters, what was known, what is new and a roadmap; Section 9 gives the status of the
questions, open problems, reproducibility and AI use).
DOI 10.5281/zenodo.24723255 (concept 10.5281/zenodo.24723254).
Status: unrefereed candidate; internal AI-assisted review, proof audits and computation only.

## Notation

D ∈ {0,1} the event; π = P(D = 1) ∈ (0,1) the prior; X_1, ..., X_m reports in (0,1). Calibrated: E[D | X_i] = X_i
a.s. Posterior Z = E[D | X_1, ..., X_m]. Link g: (0,1) → R continuous, strictly increasing; weights a_i > 0, prior
weight β = 1 − Σ a_i ≥ 0. Pool (eq. 2): g(Z) = Σ a_i g(X_i) + β g(π). A law is *compatible* if the reports are
calibrated, differ with positive probability and the pool holds a.s. Student link F_ν^{-1} (ν degrees of freedom);
Kaniadakis link g_κ(p) = sinh(κ logit p)/κ, tail index ν = 1/κ. Tail index ν_± of G = g^{-1} via regular variation.

## Claims and where they are proved

| ID | Claim | Location | Status / dependence |
|---|---|---|---|
| EX | Two explicit countable laws with rational reports (1/2, 13/14, 97/98, ...; and a bounded piecewise-linear link) in which two calibrated experts always disagree and an equal-weight pool without constant is exact; E\|X1−X2\| = 3/13, excess Brier loss 169/9700 | Examples 3.1, 3.2 | written proof; checked in exact rationals by `code/check_exact.py` |
| TRI | For every positive (α_0, α_1, α_2) summing to one, a link making experts and prior all positively weighted (refutes the three-coefficient conjecture) | Proposition 3.3 | written proof; three triples checked |
| CONC | Link concave on the odds scale forces consensus for every weight vector (logit, probit, identity, Student ν ≥ 1, Kaniadakis κ ≤ 1) | Lemma 4.1 | written proof |
| BND | With β > 0 an exact pool needs unbounded transformed reports | Lemma 4.2 | written proof |
| CUT | One-tail cutoff obstruction for general links | Theorem 4.3 | written proof; cutoff inequality sampled by `check_tails.py` |
| MAIN | Student and Kaniadakis links: compatible law exists iff Σ a_i^ν > 1, every m ≥ 2, every β ≥ 0; failure forces equal reports (= π if β > 0); m = 2: every prior, density positive a.e.; never for logit/probit | Theorem 1.1 (proof Section 6) | written proof from Lemmas 4.1, 4.5, 4.6, Theorems 4.3, 5.2, 5.3 |
| CRIT | Equal split: β_crit = 1 − m^{1−1/ν}; at ν = 1/2: 1/2 (m = 2), 3/4 (m = 4); β_crit → 1 as m → ∞; three weights 1/3: ν = log 2/log 3 | eq. (4), Section 1 | arithmetic; values in `results/tails.json` |
| ASYM | Two experts, β > 0, general tails: compatible iff a^{ν*} + b^{ν*} > 1 with ν* = max(ν+, ν−) (the lighter tail decides) | Theorem 6.1 | written proof |
| OSG | Compact scale: consensus forced for every weight vector iff the log-derivative modulus satisfies Osgood's divergence condition (class-level) | Theorem 7.1 | written proof |
| APX | Disagreement bounded by pool error and calibration errors, constant c = (1 − 1/e) e^{−1−V} | Theorem 7.2 | written proof; constant sampled by `check_tails.py` |
| FP | Prior need not be a diagonal fixed point (Ψ(1/2,1/2) = 1/2 + 192^{−2}) | Proposition 8.1 | exact check |
| PRI | One analytic rule with a single interior diagonal fixed point (≈ 0.8049) compatible with every prior in (0,1), smooth positive densities | Theorem 8.2 | written proof; Gaussian and smoothed constructions checked by `check_analytic.py` |

## Evidence

- [code/check_exact.py](code/check_exact.py) → [results/exact.json](results/exact.json): 873 exact checks.
- [code/check_analytic.py](code/check_analytic.py) → [results/analytic.json](results/analytic.json): 84 checks (floats against fixed tolerances 2e-12, 1e-13).
- [code/check_tails.py](code/check_tails.py) → [results/tails.json](results/tails.json): 869 checks (mpmath, 60 digits).
- [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [ENVIRONMENT.txt](ENVIRONMENT.txt): release replay; [REVIEW_SUMMARY.md](REVIEW_SUMMARY.md): internal review; [RESEARCH_GATES.json](RESEARCH_GATES.json): prior-art and limitation records; [refs.bib](refs.bib): bibliography.
- The computations test examples, constants and selected proof steps; no proof depends on them.

## Limits

- Existence results for constructed information structures; forecasts approach 0 and 1 (unavoidable when β > 0). Not a pooling recommendation.
- Open: links with zero prior weight in general; Theorem 6.1 for m ≥ 3; densities for m ≥ 3; quantitative tail threshold on unbounded scales.
- Literature search of limited scope; some deference and extremizing papers were not obtained and are not cited.
- No human referee, independent reproduction or proof-assistant formalisation.

## Replay and records

Commands in [README.md](README.md). CI: [.github/workflows/replay.yml](.github/workflows/replay.yml). Hashes: [MANIFEST.sha256](MANIFEST.sha256). Licences: [LICENSE.md](LICENSE.md); citation: [CITATION.cff](CITATION.cff).
