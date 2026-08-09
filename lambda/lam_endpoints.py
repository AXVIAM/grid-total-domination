#!/usr/bin/env python3
"""Full-precision certified endpoints for the cylinder eigenvalues.

Reads lam_results.txt (L_mid and certified relative bracket width per
even width m) and emits outward-rounded endpoints for L(m) and for
c2(m) = L(m)^(1/m): lo = mid*(1 - rel), hi = mid*(1 + rel), computed at
high precision and rounded outward, so [lo, hi] contains the certified
bracket. The digits quoted in the paper's table are a truncated common
prefix of lo and hi. Writes lam_endpoints.txt.
"""
from mpmath import mp, mpf, nstr, power

mp.dps = 60

OUT = open("lam_endpoints.txt", "w")
OUT.write("# Outward-rounded certified endpoints derived from lam_results.txt.\n")
OUT.write("# Per width m: L_lo <= L(m) <= L_hi and c2_lo <= L(m)^(1/m) <= c2_hi.\n")
for line in open("lam_results.txt"):
    line = line.strip()
    if not line or line.startswith("#"):
        continue
    fields = dict(tok.split("=", 1) for tok in line.split() if "=" in tok)
    m = int(fields["m"])
    mid = mpf(fields["L_mid"])
    rel = mpf(fields["bracket_rel"])
    # Safety margin: rel is the FULL certified bracket width, applied to
    # each side of the midpoint, so [lo, hi] is at least double the true
    # bracket; pad additionally absorbs the print truncation of mid
    # (~5e-45 relative), which the doubled width already dominates.
    pad = mpf("1e-44") * mid
    L_lo, L_hi = mid * (1 - rel) - pad, mid * (1 + rel) + pad
    c_lo = power(L_lo, mpf(1) / m)
    c_hi = power(L_hi, mpf(1) / m)
    OUT.write(f"m={m} L_lo={nstr(L_lo, 46)} L_hi={nstr(L_hi, 46)} "
              f"c2_lo={nstr(c_lo, 46)} c2_hi={nstr(c_hi, 46)}\n")
OUT.close()
print(open("lam_endpoints.txt").read())
