Independent verification engine and scripts (2026-08-06).
Written from the manuscript text alone, as an independent check on the
production code: engine.c is a from-scratch broken-profile implementation
with different data organization and no shared code with the engines in
engines/. Confirmed: a(31)-a(34) in full (digit counts + leading/trailing
fingerprints; a(31) also against the value posted in the public OEIS
A133793 discussion history); all ten cylinder eigenvalues of the paper's
table to 18 digits (80-bit CW brackets, e*.log); the domination-side
checks; the fit; the PSLQ residuals. The n*.log and e*.log files are the
raw run outputs. A second campaign (2026-08-09) reproduced a(35)
through a(38) by residues at two moduli (10^8 and a 63-bit prime),
both parity phases for odd n, opening with a gate that reproduced
a(34) against the b-file: verify_high_terms.job is the driver (paths
generalized for this repository), veng_runs.txt the raw engine
output, verify_high_summary.txt the verdict (all match; even terms
checked against f(n) directly). Build: gcc -O2 -pthread -o engine engine.c -lm; the
binary takes (mode m n flavor phase [mod] [logslots]), mode c for counts
and e for eigenvalue brackets; val_engine.py expects it copied to
./engine_cnt and ./engine_eig. verify1.py through verify3.py and
verify_dom/fit/pslq.py are pure Python (numpy, mpmath) and run directly.
Third-party source material consulted during this check
(Mertens' TeX source, OEIS history pages) is not redistributed here; see
the repository README for pointers to the originals.
