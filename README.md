# Total dominating sets of the n x n grid: code and data

Code, data, and verification records for the paper "The growth
constant of total dominating sets of the square grid" (submitted).
The sequence is OEIS A133793; the terms
a(31) through a(38) here are new, and the growth constant is

    lambda = 1.9153166741185... ,

with the proven bracket 1.9048 < lambda < 1.9230 and fourteen digits
computed (tier definitions in the paper, Section 7).

Everything below runs on a stock Linux machine with gcc, Python 3,
numpy, matplotlib, and mpmath. No other dependencies. Each directory
is self-contained: run its scripts from inside it.

## Layout

    engines/              term engines: covering DP over the
                          two-coverings decomposition, exact and
                          modular, plus the CRT reconstruction drivers
    lambda/               growth-constant pipeline: certified cylinder
                          eigenvalues, strip brackets, error model,
                          concordance estimators, PSLQ exclusion
    checks/               independent checkers sharing no code with
                          the machinery they test
    verification_engine/  a from-scratch reimplementation written from
                          the manuscript text alone during review,
                          with its raw run logs (see its README.txt)
    review/               condensed records of the adversarial review
                          rounds disclosed in the paper

## Reproducing the terms (engines/)

The decomposition splits a(n) into a product of two covering counts f
and g (f = g for even n). `tdom_brute.py` checks the decomposition
itself against direct enumeration at small n. `tdom_fast.py` is the
exact big-integer oracle:

    python3 tdom_fast.py 13        # a(3)..a(13), matches A133793

Production terms come from the modular engine plus Chinese Remainder
reconstruction:

    gcc -O3 -pthread -o tdom_shard2 tdom_shard2.c
    python3 tdom_crt.py 20         # reconstructs a(3)..a(20) with
                                   # oracle and known-term validation

`tdom_crt.py` validates every reconstruction against the exact oracle
and against published terms before trusting anything new; it prints
ALL VALIDATIONS PASSED on success. `tdom_crt2.py` implements the
overdetermined reconstruction used by the production batch runs
(spare primes must agree with the reconstruction); it is a library,
imported by the batch drivers rather than run directly. The other engines are the
lineage: `tdom_mt.c` (row-at-once, exact, n <= 11), `tdom_bp.c`
(broken-profile, single-thread), `tdom_bpt.c` (threaded), `tdom_mod.c`
and `tdom_shard.c` (earlier modular variants). `b133793_new.txt` is
the full b-file, a(0) through a(38). Production sizes are expensive
in both time and memory (the frontier holds millions of states; the
paper's Section 6 gives the scaling); `tdom_batch_results.txt` in
lambda/ records a(32) through a(38) in full.

## Reproducing the growth constant (lambda/)

Certified cylinder eigenvalues (the paper's Table 3):

    python3 lam_cyl2.py 8          # appends to lam_results.txt
    python3 lam_cyl2.py 10         # ... and so on; cost grows fast
                                   # with width (m=26 is a long,
                                   # memory-heavy run)

Float arithmetic only seeds the test vector; the bracket on each
eigenvalue is exact-integer Collatz-Wielandt. `lam_results.txt` holds
the certified values for m = 8..26 as computed; `lam_endpoints.py`
derives the outward-rounded endpoint file `lam_endpoints.txt` behind
the paper's table. Certified strip brackets (the proven bound, the
paper's Table 2):

    python3 lam_concordance.py 16  # builds the strip edge caches
    python3 lam_strip_certify.py 16 fix
    python3 lam_strip_certify.py 16 free
    python3 lam_strip18.py 18 fix  # width 18 (the proven bracket):
    python3 lam_strip18.py 18 free # builds its own aggregated edge
                                   # lists; ~300M edges per flavor

Analysis:

    python3 lam_fit.py             # damped-cosine error model, windows,
                                   # backcast (paper Section 7)
    python3 lam_concordance.py 16  # five-estimator concordance table;
                                   # writes estimator_series.txt
    python3 lam_pslq.py            # closed-form exclusion protocol
    python3 fig_residuals.py       # the paper's residual figure
    python3 lam_extrap.py          # term-based extrapolation (also the
                                   # canonical store of verified terms)

Stored outputs of all of these are in this directory
(`concordance_m16_final.txt`, `pslq_results.txt`, and so on); fresh
runs reproduce them.

## Independent checks (checks/)

    python3 cover_brute_check.py   # covering counts for all three
                                   # flavors vs direct enumeration,
                                   # zero shared code
    python3 lam_lemma_check.py     # state counts, bijection predicate,
                                   # reachability; ends ALL CHECKS PASS
    python3 dom_check2.py          # ordinary-domination side: squeeze,
                                   # collar, Mertens width-10 constant

## Verification engine (verification_engine/)

An independent implementation written from the manuscript text alone,
with different internals and no shared code, which reconfirmed a(31)
through a(34) in full and all ten cylinder eigenvalues to 18 digits.
Its README.txt describes the contents; the .log files are raw run
output.

## Third-party material

Not redistributed here: the OEIS entry and its history are at
https://oeis.org/A133793 (and A303111 for earlier term provenance);
Mertens' paper on dominating sets of grid graphs is cited in full in
the manuscript's bibliography. The b-file draft history and the
two-coverings decomposition discussion are in the A133793 edit
history.

## License

MIT, see LICENSE.
