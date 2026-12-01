# Review summary (internal, AI-assisted)

This is a public summary of the internal checking of version 0.1.0-candidate, without scores. It is not peer review,
independent reproduction or formal verification. No human referee has assessed the paper.

## What was done (17-24 November 2026)

1. **Two source drafts merged.** Two AI-assisted drafts on the same question (one on Student scales, one on
   Kaniadakis scales) were each audited line by line and merged into one paper organised by theorem.
2. **A Claude review panel** in four roles (editor, domain specialist, perspective, devil's advocate) and a
   **methodology review**. No reviewer raised a critical issue or found a mathematical error. Main requests: unify
   the two families by tail index; state the literature position precisely; verify the attribution to Dawid, DeGroot
   and Mortera against the original; make the checks fail under `python -O`.
3. **A line-by-line proof audit** and a clean replay of all scripts from a fresh copy.
4. **One revision round with extensions**: a single tail-index framework (Lemma 4.1, Theorem 4.3, Lemmas 4.4-4.6);
   the asymmetric-tail theorem (Theorem 6.1); the approximate-coherence inequality with an improved constant
   (Theorem 7.2); the fixed-point example (Proposition 8.1); precise credit to Gneiting and Ranjan, Zhang and
   Weatherson; the coherent-distribution literature (Burdzy and Pal; Cichomski) and Arieli et al. added for contrast.
5. **A re-review with a proof audit** of new and rewritten proofs: no correctness error.
6. **Attribution check against the primary sources**, including Dawid, DeGroot and Mortera (1995) read in full in the
   relevant sections (4, 4.1, 4.5, 6): their conjecture concerns the general form with unrestricted coefficients; the
   normalised version is Gneiting and Ranjan's and Zhang's statement, and Gneiting and Ranjan's Example 3.5 already
   refutes the unrestricted version. The text was corrected accordingly; the mathematics did not change.
7. **Claim-to-output binding**: every number in the text was matched to a script output.

## Objections and how they were handled

| Objection | Disposition |
|---|---|
| Two parallel papers with duplicated constructions | Merged; constructions stated once for regularly varying tails |
| Literature position overstated or imprecise | Rewritten against the primary sources; the scope of each earlier result stated |
| Constructed laws are artificial | Stated as existence results; forecasts near 0 and 1 shown unavoidable when the prior has weight (Lemma 4.2); not advice for real panels |
| Checks relied on `assert` | Replaced by explicit tests; negative controls exit 1 under `-O` |
| Not obtained: some deference and extremizing papers | Not cited; no claim depends on them |

No second-model (Astra/Codex) adversarial review ran for this release.
