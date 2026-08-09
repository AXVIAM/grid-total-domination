# Review round 5 (2026-08-09): final pre-submission panel

Four blind seats on the submission candidate: mathematical referee,
red team, journal-editor screening, and a code audit of this
repository against the paper. (A fifth computational-referee seat was
not run this round; the mathematical referee independently
reimplemented the machinery and covered its ground.) This round also
records the pre-panel literature gate that reshaped the paper.

## The literature gate (2026-08-08, before the panel)

A fresh literature check, run as a standing pre-submission gate, found
Gangloff and Talon, Theoret. Comput. Sci. 821 (2020), 87-101: proven
bounds 1.904220376 <= nu_T <= 1.923434191 for exactly this constant,
with six digits (1.915316) observed informally. An earlier draft's
claim to the first published value of the constant was therefore
wrong; it was removed and reframed with full credit before any
external submission. Their proven interval was also tighter than the
draft's width-16 strip bracket, so the certified strip computation
was extended to width 18 (about 3 x 10^8 edges per flavor, exact
integer Collatz-Wielandt as at the smaller widths; the new certifier
in lambda/lam_strip18.py reproduced the width-16 records digit for
digit before being trusted at 18). The resulting bracket
1.9048 < lambda < 1.9230 improves the published bounds on both
sides, and the paper now cites the prior work at five points.

## Verdicts

Mathematical referee: minor revision; "every theorem, lemma, and
corollary labeled as proved is, after line-by-line checking,
correctly proved"; it reimplemented the machinery from the paper's
prose with no shared code, reproduced every testable number
(including independently recomputing the width-18 brackets), and
recommended acceptance after small items. Red team: "the paper
largely survives"; its attacks on the Gangloff-Talon quotation, the
OEIS record, the bibliography, and the internal numerics all failed,
several to the last digit. Editor: return for minor revision, then
send to referees; judged the claim tiering "a model of good
practice" and the AI statement compliant with the journal's policy
point for point. Code auditor: "the codebase supports the paper's
claims"; reran the pipelines byte-identical to the stored records
and independently re-certified the width-8 cylinder eigenvalue to 42
digits with its own exact-integer code.

## Findings and dispositions

1. (Three seats independently.) A stale sentence in Section 7 said
   the width-16 table row proves the headline bracket; since the
   width-18 extension, only the width-18 row does. FIXED.
2. The abstract and the Section 7 summary stated the fourteen-digit
   window stability without the qualifier "among the four largest
   certified widths" that makes it true. FIXED in both places (the
   introduction already carried the qualifier).
3. Attribution slip: Mertens' constant 1.9547511954080(8) is his
   grid value, but the text said it was computed "by cylinder
   transfer matrices". FIXED to "the grid value ... by transfer
   matrices".
4. All seats: the public repository is cited in the paper but not
   yet located by URL. Known open item; the URL enters the paper
   when the repository is published, before submission.
5. No author affiliation or contact on the title page. FIXED
   (independent researcher plus email).
6. Referee finding on the Mertens corollary: the square-size squeeze
   invoked "the same chain" as the bracket theorem, which literally
   provides convergence only along multiples of each width; a
   remainder-strip cut with a trivial bound on the remainder factor
   completes the full-limit statement. FIXED: the proof now writes
   out the cut, and the corollary statement names both limit
   formulations explicitly.
7. Referee statement-hygiene items: the separator lemma now states
   its transposed hypotheses explicitly; the collar lemma's unused
   evenness hypothesis on n was dropped; the normalization heuristic
   in Section 3 now forward-points to the theorem that makes it
   precise. ALL FIXED.
8. Code audit: the repository README still quoted the width-16
   bracket (FIXED); engines/tdom_mt.c carried a comment promising a
   refusal above n = 11 that the code did not perform (FIXED: the
   guard is now enforced in main); the shipped estimator series had
   been overwritten by a small verification run (FIXED: regenerated
   at the production width, and the file now records which run wrote
   it); a misleading "one ulp" comment in lam_endpoints.py was
   corrected to describe the actual safety margin; the concordance
   script's hardcoded row labels misdescribed sensitivity runs at
   other widths (FIXED: labels now derive from the run width, and
   the width-15 sensitivity output was regenerated with correct
   labels); the README's description of tdom_crt2.py now says it is
   a library rather than a command-line tool.

## Residual exposures, unchanged and stated in the paper

Terms a(35) through a(38) rest on a single engine family plus the
spare-prime and opening-gate checks; certified digits beyond about
eleven rest on one certified codebase corroborated to about nineteen
digits by the independently written verification engine; the
fourteen digits of the growth constant are certified per width and
concordant across widths but are not proved digits of lambda, for
which the only rigorous statement is the width-18 bracket.

## Post-round resolution (2026-08-09)

The residual exposure on the terms is closed: the verification engine
was run on a(35) through a(38) (twelve runs: both moduli per term,
both parity phases for odd terms, opening with a gate that reproduced
a(34) against the b-file). Verdict: all match, with the even terms
checked against f(n) directly. The paper's single-engine caveat has
been replaced by the reproduction statement; the raw run log and
verdict file are in ../verification_engine/. The remaining stated
exposures are unchanged: certified digits beyond about eleven rest on
one certified codebase corroborated by the independent engine, and
the fourteen digits of the growth constant are computed, not proved,
with the width-18 bracket the only rigorous statement about lambda
itself.
