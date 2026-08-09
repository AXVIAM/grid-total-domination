# Review round 4 (2026-08-06): code audit and forensic anchoring

Two seats with a different angle: audit the codebase itself for flaws
that would produce internally consistent but wrong answers, and anchor
everything externally on the assumption that the whole pipeline might
be wrong-but-consistent.

## Code auditor (line-by-line, with mutation testing)

The covering predicate was found clean everywhere: open neighborhood,
parities, boundaries, odd-n f/g handling, initial and accepting
states; mutation tests confirmed the harnesses catch parity,
exemption, initialization, and acceptance errors. The certification
path is sound: no float leakage into certified quantities, positivity
by construction, complete edge lists, reachable class equals full
state set. The modular/CRT path is clean: no off-by-one in the prime
bank, Garner reconstruction correct, spare primes compare genuinely
independent runs, no overflow in used ranges. Findings, fixed the
same day:

1. A cross-window agreement figure in the draft ("3e-19") was wrong
   (actual: about 4e-17 across windows, 3e-18 for the two largest);
   traced to a summary line in a working note that contradicted its
   own data and propagated to the paper. Corrected everywhere.
2. The cylinder table printed rounded midpoints while the text
   claimed endpoint digits. Fixed: the table now prints truncated
   common prefixes of both bracket endpoints (four rows' last digits
   changed), and the caption describes exactly that. All digit-tier
   counts were unaffected and re-verified.
3. A sentence claimed a runtime Fibonacci state-count check that did
   not exist; corrected to what is actually done (eigenvalue runs
   report state counts verified against L(m); strip counts verified
   in the checker harness).
4. engines/tdom_mt.c silently overflows its 128-bit product when
   printing a(n) for n >= 12, outside its documented n <= 11 use;
   nothing published was affected; a guard comment was added.
5. checks/lam_lemma_check.py's summary verdict was permanently False
   from a wrong free-strip state-count expectation; fixed, and the
   checker now passes on correct expectations.
6. A stale docstring annotation in lambda/lam_extrap.py misconnected
   Mertens' constant to these terms; corrected.
7. The paper misstated the PSLQ input as the 16-digit three-width
   value; the code used the 17-digit two-width value. Paper corrected.
8. Scope note: cover_brute_check cannot catch open-versus-closed
   neighborhood errors (that distinction lives above the covering
   formulation); that burden sits on engines/tdom_brute.py plus the
   known-term matches, which the auditor re-ran and confirmed.

## Forensic seat (external anchoring)

Fetched the OEIS entry, its revision history, and draft b-files
fresh; wrote three independent counters from the definition alone.
Anchored clean: all 31 externally checkable terms digit for digit;
the provenance narrative confirmed by the OEIS revision history;
perfect squares; fingerprints; the growth-law fit; the digit-tier
counts recomputed independently (14/16/17 exactly); Mertens'
constants, conjecture sentence, and signature counts verified against
his TeX. The same two substantive discrepancies as the code auditor
(the cross-window figure, the PSLQ digit count) and two provenance
nits, all fixed. Final statement: the external record supports the
pipeline with high confidence; wrong-but-consistent is excluded for
a(2) through a(31). Residual exposure, stated in the paper: a(35)
through a(38) are single-engine, and certified digits beyond about
eleven rest on one certified codebase corroborated to about nineteen
digits by the independent engine.

## Meta

Both seats converged on the same two substantive discrepancies, and
both were description-versus-evidence gaps, not mathematical or code
errors. The predicate, the CRT, the certification substance, and
every externally anchorable value survived definition-level
recomputation from outside the pipeline, mutation testing of the
checkers, and fresh external anchors.
