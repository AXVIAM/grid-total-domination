#!/usr/bin/env python3
"""Certified CW brackets for the STRIP operators (fix and free), for the
paper's rigorous-bracket table. Same certification discipline as
lam_cyl2.py: float power iteration only seeds the vector; the bracket is
exact-integer Collatz-Wielandt (min/max component ratios of one exact
apply), valid for any entrywise positive vector. Edge lists come from
lam_cache_strip (built by lam_concordance.py; multiplicities appear as
repeated (src,dst) pairs, which exact addition handles correctly).
Usage: lam_strip_certify.py m flavor [passes]
Appends to lam_strip_brackets.txt: certified [lo,hi] for Lambda_x(m)
and the induced bracket on Lambda^(1/m) with outward rounding.
"""
import sys
import numpy as np
from fractions import Fraction
from mpmath import mp, mpf, nstr

def run(m, flavor, passes=3, scale_digits=30):
    z = np.load(f"lam_cache_strip/{flavor}{m}.npz")
    n, src, dst = int(z['n']), z['src'], z['dst']
    v = np.ones(n)
    lam = 0.0
    for it in range(20000):
        w = np.bincount(dst, weights=v[src], minlength=n)
        mx = w.max()
        w /= mx
        if it > 50 and abs(mx - lam) < 1e-11 * mx:
            break
        lam, v = mx, w
    S = 10 ** scale_digits
    vi = [max(int(x * S), 1) for x in v.tolist()]   # entrywise positive
    src_l, dst_l = src.tolist(), dst.tolist()
    lo = hi = None
    for p in range(passes):
        w = [0] * n
        for k in range(len(src_l)):
            w[dst_l[k]] += vi[src_l[k]]
        lo = min(Fraction(w[i], vi[i]) for i in range(n))
        hi = max(Fraction(w[i], vi[i]) for i in range(n))
        mxw = max(w)
        shift = mxw // S
        vi = [max(x // shift, 1) for x in w] if shift > 0 else w
    mp.dps = scale_digits + 15
    lo_m = mpf(lo.numerator) / mpf(lo.denominator)
    hi_m = mpf(hi.numerator) / mpf(hi.denominator)
    # outward-rounded m-th roots (directed): nudge by one ulp at dps
    root_lo = (lo_m ** (mpf(1) / m)) * (1 - mpf(10) ** -(scale_digits + 5))
    root_hi = (hi_m ** (mpf(1) / m)) * (1 + mpf(10) ** -(scale_digits + 5))
    rel = float((hi_m - lo_m) / lo_m)
    line = (f"m={m} {flavor} states={n} edges={len(src_l)} "
            f"L_lo={nstr(lo_m, 25)} L_hi={nstr(hi_m, 25)} rel={rel:.1e} "
            f"root_lo={nstr(root_lo, 25)} root_hi={nstr(root_hi, 25)}")
    with open("lam_strip_brackets.txt", "a") as f:
        f.write(line + "\n")
    print(line, flush=True)

if __name__ == "__main__":
    run(int(sys.argv[1]), sys.argv[2],
        int(sys.argv[3]) if len(sys.argv) > 3 else 3)
