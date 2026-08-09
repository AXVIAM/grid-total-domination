# Review round 2 (2026-08-06): repaired draft

Same five blind seats, on the repaired draft.

## Verdict shift

The mathematical referee reimplemented the machinery from the paper's
own text, verified it against brute force and the OEIS, and checked
every proof line by line: errors found, none; verdict minor revision.
The computational referee found no numerical claim that failed
verification. The red team found no fatal error and opened by listing
fifteen failed attacks, including cell-by-cell checks of the collar
and squeeze arguments. The editor returned only for TODO completion
(repository URL, bibliography, MSC codes, figures). The cold reader
restated the paper's four-tier epistemics correctly after one pass
and rebuilt the width-4 operator from the text alone for the fixed
and cylinder flavors; the free flavor was the gap.

## Round-2 findings, all repaired in the next draft

- Crossed theorem labels between introduction and body.
- The free flavor was under-specified: transition-rule modifications
  for free and cylinder stated; free-flavor reachability and
  primitivity covered explicitly. New computation closing the red
  team's top finding (the upper half of the proven bracket rested on
  an unvalidated operator): checks/cover_brute_check.py enumerates
  every chooser subset directly, zero shared code with the transfer
  machinery, and reproduces the counts for all three flavors at even
  and odd sizes, m=4..6, n=3..6, exactly. The paper states this.
- Odd column counts formalized (one uncomposed step appended).
- Two-dimensional existence proof: transposed-monotonicity clause and
  the N = M+2 boundary case covered explicitly.
- Free-strip state-count remark corrected: the odd-m count is
  convention-dependent; stated.
- Bracket proof: subsequence and even-k notes added; upper bound
  written out.
- Certification description aligned with the code: rescaling maps
  entries to at least 1, positivity by construction, reachable-class
  restriction stated, outward rounding of the m-th roots stated.
- Digit-reporting rule stated as a rule before application.
- Estimator accounting rewritten honestly; surface-factor
  cancellation explained; odd-width convention fixed.
- PSLQ: coefficient-budget rule, log/surd bounds, implementation and
  tolerance named, margin stated.
- Mertens section: transferred lemmas stated with inequalities;
  domination normalization sentence (per-column, no squaring);
  conjecture quoted verbatim; float tier label on the width-10 check;
  his constant printed in his own notation, 1.9547511954080(8), to
  fourteen digits (a misprint was fixed).
- Digit-string policy adopted: "lambda =" is kept but never naked;
  every digit string is governed by a tier verb (agree on / we
  compute / we estimate), matching field convention.
- Terms table: every new term fingerprinted by leading and trailing
  digits; a(32)'s check relabeled "unsharded variant (shared rule)";
  single-engine status of the top terms stated with an invitation to
  independent confirmation.

## Note

The round-2 panel independently confirmed the round-1 repairs: the
reflection argument, the class-swap collar, the digit-rule
application, the separator existence proof, and the squeeze all
survived line-by-line verification by a referee who rebuilt the
machinery from the text alone. All round-2 findings were description,
not mathematics.
