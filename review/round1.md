# Review round 1 (2026-08-06): first full draft

Five reviewer seats, blind, on the complete first draft: mathematical
referee (line-by-line proof verification), computational referee,
journal editor, hostile red team, cold first-time reader. Verdicts:
major revision (both referees), return-before-refereeing (editor). No
result was found false; the findings were claims stated stronger than
their support, plus two genuine proof-step errors. Deduplicated
findings, by severity, each with its disposition.

## A. The headline digit claim (found by all five seats)

Table of cylinder values contradicted the claimed seventeenth digit:
under the draft's own agreement rule the certified widths shared only
sixteen digits. The reporting rule itself was unsound as stated (an
oscillating sequence lets nearby widths agree near a cosine
zero-crossing away from the limit), and one bracket-width sentence
("each below 10^-38") was false at m=26 (1.1e-38).
DISPOSITION: value restated with digit seventeen tiered as supported;
rule restated; sentence fixed. (Superseded again in round 3, which
tightened the computed tier to fourteen digits; see round3.md.)

## B. Epistemic tier blur in abstract and introduction (4 of 5)

Per-width eigenvalue certification was phrased so as to read as
certification of lambda itself; rigorous for lambda is only the
fix/free strip bracket, and the squeeze gives convergence with no
rate. "First value in the literature" was unhedged in the abstract.
DISPOSITION: the section's tier language propagated to abstract and
displayed equation; hedges made uniform.

## C. Two proof-step errors (3 of 5 each)

C1. The color classes of the checkerboard coloring are not exchanged
by a half-turn (which preserves the parity of r+c); the correct
symmetry is the reflection (r,c) -> (r, n+1-c), which swaps classes
exactly when n is even. The conclusion f = g stands; the proof step
was wrong. DISPOSITION: reflection argument substituted.
C2. The collar argument embeds a strip shifted by one row, flipping
the inherited coloring; the embedded configuration lands in the wrong
class as defined. The lemma survives via class-swap invariance of
even-height strips, which was never stated. DISPOSITION: class-swap
invariance stated as its own lemma; preamble fixed.

## D. Odd sizes outside the formalism (4 of 5)

The operators were defined for even sizes, but the terms include odd
n, the ratio estimators use odd widths, and a remark quotes odd-m
counts. DISPOSITION: strips defined for all m, n; evenness confined
to the cylinder wrap and the perfect square; odd-n computation (f and
g separately, color-swapped runs) stated.

## E. Mertens corollary gaps (3 of 5)

Stacking omitted from the transfer inventory; primitivity for the
domination operators never established; the equated "cylinder growth
rate" not matched precisely to Mertens' formulation; and an
attribution error: the draft called his cyclic signature counts Pell
numbers (they are not; his Pell identification is for the grid
signature counts 3, 7, 17, 41, 99). DISPOSITION: all four fixed;
conjecture quoted; transferred lemmas listed with their inequalities.

## F. Validation claims overbilled (computational referee + red team)

The CRT spare-prime check catches per-run faults, not a deterministic
bug identical across primes; terms a(33)-a(38) rested on one engine
family; the perfect-square check was vacuous as presented; the
big-integer oracle was never described. DISPOSITION: each claim
restated to exactly what the computation establishes; per-term engine
provenance added to the terms table; single-engine status of the top
terms stated plainly.

## G. Estimator claims (4 of 5)

Estimator count inconsistent between intro and body; the cylinder
appeared in its own confirmation list; "independent" overstated
(shared eigensolver and transition rule); ten-eleven digit agreement
phrased to suggest more. DISPOSITION: fixed count, honest accounting
(two independent data sources, five variants), cylinder removed from
its own confirmation, agreement scoped to ten digits.

## H. Existence theorem compressions (3 of 5)

The 2D Fekete step was outsourced to a citation; flank convergence
needed a stated supermultiplicativity; the counts-to-eigenvalue link
needed its boundary-functional support conditions; the upper-bound
computation was compressed to "the same computation". DISPOSITION:
self-contained cross-separator argument written out; the referee's
direct sandwich chain adopted; support conditions stated; upper bound
expanded.

## I. Damped-cosine honesty (computational referee + red team)

Five parameters fit on five points with lambda co-fitted; the
backcast validates the decay law, not the extrapolated digits;
"validated on held-out widths" overstated. DISPOSITION: parameter and
degree-of-freedom count stated; reframed as consistency plus
backcast; "validated" removed from the abstract; width-14 row added.

## J. PSLQ section (computational referee + red team)

The 12-digit input was rounded, not truncated (under true truncation
the residual differs); exclusions are conditional on computed digits;
per-degree coefficient bounds unstated. DISPOSITION: wording fixed;
conditionality stated; bounds reported per degree.

## K. Structure and completeness (editor + reader)

States theorem moved forward; transition rule written out fully;
strip-bracket table (the only fully rigorous digits) and residual
figure added; bibliography engagement with the total-domination,
domination-polynomial, and lattice growth-constant literatures;
attribution norms; MSC codes; assorted small fixes. DISPOSITION:
applied across the following drafts.

## Bottom line

No reviewer disputed the mathematics' truth; every reviewer disputed
claim-strength calibration somewhere. Three independent line-by-line
verifications confirmed the proof architecture while catching C1/C2.
