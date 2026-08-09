# Review round 3 (2026-08-06): draft v4

Mathematical referee and red team seats. Verdicts: referee minor
revision ("a careful, correct, and unusually honest paper", not a
single discrepancy across several dozen recomputed numbers); red team
found no fatal item and confirmed all proofs under line-by-line
attack, with real hits on claim tiering and attribution.

## The independent verification engine

The round-3 referee built its own engine from the manuscript text
alone (different data organization, no shared code; the code and raw
logs are in ../verification_engine/) and independently recomputed
a(31) through a(34): all digit counts and all leading and trailing
fingerprints match the paper's table exactly, with a(31) additionally
cross-checked against the full 269-digit value in the public OEIS
history. It verified all ten cylinder eigenvalues to 18 digits by an
independent 80-bit Collatz-Wielandt computation, all six strip
endpoints, the fit parameters (reproducing the model limit to 19
digits), both PSLQ residuals, the specimen cubic, and the
domination-side checks including Mertens' signature counts and his
width-10 constant. Consequence: terms 31-34 gained genuinely
independent recomputation; only 35-38 remain single-engine, and the
paper says so. The referee also consulted Mertens' TeX directly and
confirmed the conjecture quote, the torus-cylinder theorem, and the
king-graph conjecture verbatim.

## The reporting rule (red team attack, led to option A)

The red team recomputed everything and showed: widths 22 and 26 sit
near cosine sign-changes, so their residuals are phase-suppressed
below the local envelope and the 16-digit agreement is partly
plateau-assisted, the very accident the rule claimed to exclude; the
rule's width-count did the work (two widths share 17 digits, three
share 16, four share only 14); and the rule's period parameter was
measured from the same data it governed. The digits are almost
certainly right (the model concurs and the independent engine matches
to 18 digits), but the tier label "computed" was not robustly earned
for digits 15-16. DISPOSITION: the most conservative option was
adopted. The paper reports as computed the fourteen digits stable
under every choice of comparison window among the four largest
certified widths; digits fifteen and sixteen are reported as agreed
by the three largest widths, digit seventeen as supported, and the
model's further digits as conjectural. The rule's provenance (adopted
after this review) is stated in the paper.

## Attribution (red team, must-fix)

The two-coverings decomposition is Howroyd's observation, from the
OEIS collaboration; the draft's Section 2 presented it without
attribution. DISPOSITION: Section 2 now credits Howroyd for the
observation, with the proof and the machinery built on it supplied by
the paper; the terms table qualifies his a(31) recomputation as an
independent implementation of the same reduction.

## Mechanical findings, all repaired

Garbled sentence from a round-2 edit; estimator-variant count
mismatch between intro and body; term provenance traced to A303111
(Howroyd, 2018) and cited; primitivity parenthetical scoped to
m >= 2; figure caption softened (the m=8 residual deviates from the
fitted law by about a factor of two) and made explicit that widths
18-26 lie on the curve by construction; certificate scope disclosed
(exact-rational relative to the constructed matrices); summary
sentence no longer conflates estimator agreement with certified
concordance; the Mertens corollary gained the two-line
simultaneous-limit argument and the fuller conjecture quote; the
transferred inequalities became a formal lemma; the AI-disclosure
note moved into compiled text; PSLQ intro sentence scoped to small
coefficients; bracket-width range stated exactly; "reproduces his
constant" tightened to the actual 3.4e-10 agreement; a phantom
convention reference fixed by fixing a convention; the single-engine
qualifier surfaced in the introduction.
