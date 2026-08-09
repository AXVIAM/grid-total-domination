#!/usr/bin/env python3
"""Production cylinder pipeline v2: two-phase operators + exact-integer
power refinement. Memory-viable to width ~26-28.

Structure: even-phase states E and odd-phase states O; one-column operators
A: E->O and B: O->E stored as separate edge lists (quadratically smaller than
the composite BA). Dominant eigenvalue L(m) of BA certified by Collatz-
Wielandt using EXACT integer arithmetic only:

  refinement loop (all exact): v <- round(BA v / 10^k) with per-step
  rescaling to SCALE digits; each pass computes exact component ratios of
  (BA v)_i / v_i whose min/max rigorously bracket L(m). Float stage only
  SEEDS the vector; no float value is ever trusted.

Appends to lam_results.txt. Usage: lam_cyl2.py M [SCALE_DIGITS] [PASSES]
"""
import os
import sys
import time
import numpy as np
from fractions import Fraction
from mpmath import mp, mpf, nstr

CACHE = "lam_cache2"

def build(m):
    os.makedirs(CACHE, exist_ok=True)
    path = f"{CACHE}/m{m}.npz"
    if os.path.exists(path):
        z = np.load(path)
        return (int(z["nE"]), int(z["nO"]),
                z["a_src"], z["a_dst"], z["a_wt"],
                z["b_src"], z["b_dst"], z["b_wt"])
    FULL = (1 << m) - 1
    CH = [0, 0]
    for r in range(m):
        CH[r & 1] |= 1 << r
    CV = [FULL ^ CH[0], FULL ^ CH[1]]
    rot1 = lambda x: ((x << 1) | (x >> (m - 1))) & FULL
    rotm1 = lambda x: ((x >> 1) | ((x & 1) << (m - 1))) & FULL

    def step(state, p):
        Wprev, Pprev = state
        ch = CH[p]
        if Pprev & ~ch:
            return []
        freebits = ch & ~Pprev
        out = []
        s = freebits
        while True:
            W = s | Pprev
            covered = rot1(W) | rotm1(W) | Wprev
            out.append((W, CV[p] & ~covered))
            if s == 0:
                break
            s = (s - 1) & freebits
        return out

    # discover even-phase and odd-phase state sets
    E = {(0, 0)}
    O = set()
    frontier = [(0, 0)]
    phase = 0
    while True:
        nxt = set()
        for st in frontier:
            for s2 in step(st, phase):
                tgt = O if phase == 0 else E
                if s2 not in tgt:
                    tgt.add(s2)
                    nxt.add(s2)
        if not nxt:
            # alternate once more to be safe: continue until both stabilize
            if phase == 1:
                break
            phase = 1
            frontier = list(O)
            continue
        frontier = list(nxt)
        phase ^= 1
    # closure loop above is approximate; do a clean double sweep
    for _ in range(4):
        for st in list(E):
            for s2 in step(st, 0):
                O.add(s2)
        for st in list(O):
            for s2 in step(st, 1):
                E.add(s2)
    Es = sorted(E); Os = sorted(O)
    ei = {s: i for i, s in enumerate(Es)}
    oi = {s: i for i, s in enumerate(Os)}
    from array import array
    a_src, a_dst = array('q'), array('q')
    for i, st in enumerate(Es):
        for s2 in step(st, 0):
            a_src.append(i); a_dst.append(oi[s2])
    b_src, b_dst = array('q'), array('q')
    for i, st in enumerate(Os):
        for s2 in step(st, 1):
            b_src.append(i); b_dst.append(ei[s2])
    A = (np.frombuffer(a_src, np.int64).copy(), np.frombuffer(a_dst, np.int64).copy())
    B = (np.frombuffer(b_src, np.int64).copy(), np.frombuffer(b_dst, np.int64).copy())
    # weights are all 1 at one-column granularity (each (state,W) distinct)
    a_wt = np.ones(len(A[0]), np.float64)
    b_wt = np.ones(len(B[0]), np.float64)
    np.savez_compressed(path, nE=len(Es), nO=len(Os),
                        a_src=A[0], a_dst=A[1], a_wt=a_wt,
                        b_src=B[0], b_dst=B[1], b_wt=b_wt)
    return len(Es), len(Os), A[0], A[1], a_wt, B[0], B[1], b_wt

def float_stage(nE, nO, a_src, a_dst, b_src, b_dst, iters=3000, tol=1e-15):
    v = np.ones(nE)
    lam = 0.0
    for it in range(iters):
        u = np.bincount(a_dst, weights=v[a_src], minlength=nO)
        w = np.bincount(b_dst, weights=u[b_src], minlength=nE)
        mx = w.max()
        w /= mx
        if it > 30 and abs(mx - lam) < tol * mx:
            return mx, w
        lam, v = mx, w
    return lam, v

def exact_refine(nE, nO, a_src, a_dst, b_src, b_dst, v_float,
                 scale_digits, passes):
    """Exact-integer CW refinement. Returns final (lo, hi) Fractions."""
    S = 10 ** scale_digits
    v = [max(int(x * S), 1) for x in v_float]
    a_s = a_src.tolist(); a_d = a_dst.tolist()
    b_s = b_src.tolist(); b_d = b_dst.tolist()
    lo = hi = None
    for p in range(passes):
        u = [0] * nO
        for k in range(len(a_s)):
            u[a_d[k]] += v[a_s[k]]
        w = [0] * nE
        for k in range(len(b_s)):
            w[b_d[k]] += u[b_s[k]]
        lo = min(Fraction(w[i], v[i]) for i in range(nE))
        hi = max(Fraction(w[i], v[i]) for i in range(nE))
        # rescale w back to ~SCALE digits (any positive vector is valid)
        mx = max(w)
        shift = mx // S
        if shift > 0:
            v = [max(x // shift, 1) for x in w]
        else:
            v = w
    return lo, hi

def run(m, scale_digits=45, passes=None):
    t0 = time.time()
    nE, nO, a_src, a_dst, a_wt, b_src, b_dst, b_wt = build(m)
    tb = time.time() - t0
    lam_f, v_f = float_stage(nE, nO, a_src, a_dst, b_src, b_dst)
    tf = time.time() - t0 - tb
    if passes is None:
        passes = max(12, scale_digits // 2)
    lo, hi = exact_refine(nE, nO, a_src, a_dst, b_src, b_dst, v_f,
                          scale_digits, passes)
    mp.dps = scale_digits + 15
    lo_m = mpf(lo.numerator) / mpf(lo.denominator)
    hi_m = mpf(hi.numerator) / mpf(hi.denominator)
    mid = (lo_m + hi_m) / 2
    c2 = mid ** (mpf(1) / m)
    rel = float((hi_m - lo_m) / mid)
    line = (f"m={m} nE={nE} nO={nO} edgesA={len(a_src)} edgesB={len(b_src)} "
            f"build={tb:.0f}s float={tf:.0f}s "
            f"L_mid={nstr(mid, scale_digits)} bracket_rel={rel:.2e} "
            f"c2={nstr(c2, scale_digits)}")
    with open("lam_results.txt", "a") as f:
        f.write(line + "\n")
    print(line, flush=True)

if __name__ == "__main__":
    m = int(sys.argv[1])
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 45
    ps = int(sys.argv[3]) if len(sys.argv) > 3 else None
    run(m, sd, ps)
