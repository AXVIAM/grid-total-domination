#!/usr/bin/env python3
"""Production cylinder-eigenvalue pipeline for the lambda paper.

For even width m (cylinder = periodic rows), the covering transfer composite
T(m) has dominant eigenvalue L(m), and c_per^2(m) = L(m)^(1/m) -> lambda
exponentially (no edge term). Pipeline per width:

  1. BUILD edge list (src, dst, weight) of T(m); cache to lam_cache/m{m}.npz.
  2. FLOAT stage: numpy power iteration (bincount matvec) to ~1e-15.
  3. MP stage: mpmath refinement at DPS digits from the float vector.
  4. CERTIFY: integerize v at 10^P, one EXACT bigint apply, Collatz-Wielandt
     min/max component ratios => rigorous bracket [lo, hi] on L(m).
     (CW: for any positive v, min_i (Tv)_i/v_i <= L <= max_i (Tv)_i/v_i.)

Appends one line per width to lam_results.txt:
  m states lo_digits hi_digits c2_from_mid
All heavy arithmetic exact in step 4; steps 2-3 only shape the test vector.

Usage: lam_cyl.py M [DPS]      (single width; the job loops widths)
"""
import os
import sys
import numpy as np
from fractions import Fraction
from mpmath import mp, mpf, nstr

CACHE = "lam_cache"

def build_edges(m):
    os.makedirs(CACHE, exist_ok=True)
    path = f"{CACHE}/m{m}.npz"
    if os.path.exists(path):
        z = np.load(path)
        return int(z["nstates"]), z["src"], z["dst"], z["wt"]
    FULL = (1 << m) - 1
    CH = [0, 0]
    for r in range(m):
        CH[r & 1] |= 1 << r
    CV = [FULL ^ CH[0], FULL ^ CH[1]]

    def rot1(x): return ((x << 1) | (x >> (m - 1))) & FULL
    def rotm1(x): return ((x >> 1) | ((x & 1) << (m - 1))) & FULL

    def step(state, p):
        Wprev, Pprev = state
        ch = CH[p]
        need = Pprev
        if need & ~ch:
            return []
        freebits = ch & ~need
        out = []
        s = freebits
        while True:
            W = s | need
            covered = rot1(W) | rotm1(W) | Wprev
            P = CV[p] & ~covered
            out.append((W, P))
            if s == 0:
                break
            s = (s - 1) & freebits
        return out

    seen = {(0, 0)}
    frontier = [(0, 0)]
    while frontier:
        nxt = []
        for st in frontier:
            for s1 in step(st, 0):
                for s2 in step(s1, 1):
                    if s2 not in seen:
                        seen.add(s2)
                        nxt.append(s2)
        frontier = nxt
    states = sorted(seen)
    idx = {s: i for i, s in enumerate(states)}
    src, dst, wt = [], [], []
    for i, st in enumerate(states):
        row = {}
        for s1 in step(st, 0):
            for s2 in step(s1, 1):
                j = idx[s2]
                row[j] = row.get(j, 0) + 1
        for j, w in row.items():
            src.append(i); dst.append(j); wt.append(w)
    src = np.asarray(src, dtype=np.int64)
    dst = np.asarray(dst, dtype=np.int64)
    wt = np.asarray(wt, dtype=np.float64)
    np.savez_compressed(path, nstates=len(states), src=src, dst=dst, wt=wt)
    return len(states), src, dst, wt

def float_stage(n, src, dst, wt, iters=2000, tol=1e-15):
    v = np.ones(n)
    lam = 0.0
    for it in range(iters):
        w = np.bincount(dst, weights=wt * v[src], minlength=n)
        mx = w.max()
        w /= mx
        if abs(mx - lam) < tol * mx and it > 30:
            return mx, w
        lam, v = mx, w
    return lam, v

def mp_stage(n, src, dst, wt, v0, dps, iters=200):
    mp.dps = dps
    v = [mpf(float(x)) for x in v0]
    wt_i = [int(x) for x in wt]
    lam_prev = mpf(0)
    src_l = src.tolist(); dst_l = dst.tolist()
    for it in range(iters):
        w = [mpf(0)] * n
        for k in range(len(src_l)):
            w[dst_l[k]] += wt_i[k] * v[src_l[k]]
        mx = max(w)
        v = [x / mx for x in w]
        if abs(mx - lam_prev) < mpf(10) ** (-(dps - 4)) * mx:
            return mx, v
        lam_prev = mx
    return lam_prev, v

def certify(n, src, dst, wt, v_mp, scale_digits):
    """Exact CW bracket from integerized vector."""
    S = 10 ** scale_digits
    vi = [max(int(x * S), 1) for x in v_mp]
    w = [0] * n
    wt_i = [int(x) for x in wt]
    src_l = src.tolist(); dst_l = dst.tolist()
    for k in range(len(src_l)):
        w[dst_l[k]] += wt_i[k] * vi[src_l[k]]
    lo = min(Fraction(w[i], vi[i]) for i in range(n))
    hi = max(Fraction(w[i], vi[i]) for i in range(n))
    return lo, hi

def run_width(m, dps=40):
    n, src, dst, wt = build_edges(m)
    lam_f, v_f = float_stage(n, src, dst, wt)
    lam_mp, v_mp = mp_stage(n, src, dst, wt, v_f, dps)
    lo, hi = certify(n, src, dst, wt, v_mp, scale_digits=dps - 5)
    mp.dps = dps + 10
    lo_m = mpf(lo.numerator) / mpf(lo.denominator)
    hi_m = mpf(hi.numerator) / mpf(hi.denominator)
    mid = (lo_m + hi_m) / 2
    c2 = mid ** (mpf(1) / m)
    bracket_rel = float((hi_m - lo_m) / mid)
    line = (f"m={m} states={n} edges={len(src)} "
            f"L_lo={nstr(lo_m, dps)} L_hi={nstr(hi_m, dps)} "
            f"bracket_rel={bracket_rel:.2e} c2={nstr(c2, dps)}")
    with open("lam_results.txt", "a") as f:
        f.write(line + "\n")
    print(line, flush=True)
    return c2

if __name__ == "__main__":
    m = int(sys.argv[1])
    dps = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    run_width(m, dps)
