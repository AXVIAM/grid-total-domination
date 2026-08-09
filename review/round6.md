# Review round 6 (2026-08-09): three-pass final review, human-relayed

Format change from earlier rounds: three bounded blind passes, each a
fresh reviewing session with no project context, run one at a time
with the author relaying manuscripts and reports between sessions.
Pass A: proofs only. Pass B: numerics and cross-location consistency,
with an independent reimplementation. Pass C: claims, promises, and
coherence. Each pass carried an explicit budget rule (record
"could not settle" rather than pursue).

## Pass A (proofs): no gaps

All eleven proved results verified sound, with compressed arguments
reconstructed in full (the two-column reachability construction, the
collar's parity bookkeeping, the flank-convergence chain, the
domination transfer). Findings: two hypothesis-hygiene items, both
applied (Theorem 4 now states m >= 2 for the fixed strip; the
load-bearing primitivity paragraph now covers the cylinder flavor
explicitly). One process lesson: the pass was accidentally run on a
superseded draft, detected because two of its findings were repairs
already made - review copies now carry unique dated filenames. The
mathematical content of everything added since (the transfer lemma,
the remainder cut) was independently re-derived by this referee even
so.

## Pass B (numerics): all match

A fresh implementation written from the paper's stated transition
rule, sharing no code, reproduced: the sequence through a(13) (plus
brute force through n = 4), all state counts (F(m+2), L(m) including
271443, Remark 5's F(m+1)), all eight strip-bracket entries at 11
digits by exact Collatz-Wielandt certification, the cylinder table's
printed 18 digits at every width 8 through 18 (certified brackets,
relative width <= 6e-20; the width-18 run certified to 6e-22), the
Table 1 fingerprints against the OEIS b-file, digit counts 269-405 by
a stable quadratic fit, the domination signature counts and width-10
value, the PSLQ residuals and coefficient budgets, the 63-bit prime,
and Figure 1's marker signs at all ten widths. The digit-agreement
claims (14/16/17) verified character by character over every
comparison window. Findings, all applied: the Gangloff-Talon
stabilization is seven digits under the paper's own counting
convention, not six (three sentences corrected: seven digits,
extends by seven); the cylinder table's bracket-width column mixed
rounding directions (four entries were nearest-rounded down;
all now rounded upward, caption amended, and the introduction's
"at most 1.2e-38" now equals the table maximum exactly); the
corollary's remainder chain now states the convention
D_free(0, n) = 1 when m divides n. Not recomputed within budget:
cylinder widths 20-26 (multi-hour runs; the digit-agreement claims
about their printed values were verified as such), the residual
model's sub-print-resolution numbers, the estimator series, and the
full decimal values of the new terms beyond fingerprints.

## Pass C (claims and coherence): yes, with exceptions

The Section 1 roadmap is kept exactly; every internal forward promise
resolves where it points; terminology precedes use throughout; the
tier system survives audit everywhere except four sentences, all
applied same-day: the introduction's integer-relation sentence
misattributed the search input to the computed value (now: the
seventeen-digit supported value); the concluding remarks promoted the
estimated tier into "certified per width" (now: the supported tier);
the abstract's and introduction's Fibonacci/Lucas sentences claimed
all strip operators where Theorem 4 proves the fixed strip and
cylinder (both now say fixed); the abstract's "gives lambda = ..."
now reads "gives the computed value lambda = ...". Also applied, from
its unsettled list: a clause explaining why strips stop at width 18
while the cylinder reaches 26. Its remaining unsettled items are
external (repository deposits and citation accuracy, verified
elsewhere in this record and at entry) or accepted as-is (Remark 5
remains an unproved, unused aside, now excluded from every "prove"
claim).

## Bottom line

Across the three passes: no proof gaps, no numeric mismatches, four
tier-boundary sentences and two hypothesis nits, all repaired.
Every sentence of mathematics in the manuscript has now been either
read or independently re-derived by at least one blind reviewer;
most by two.
