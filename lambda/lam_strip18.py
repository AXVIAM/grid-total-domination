#!/usr/bin/env python3
"""Certified CW strip brackets at larger widths (memory-lean build +
limb-exact apply). Same operator and same certification discipline as
lam_concordance.py's build() and lam_strip_certify.py: float power
iteration only seeds the vector; the bracket is one exact integer apply
per pass with exact min/max component ratios (Collatz-Wielandt), valid
for any entrywise positive vector.

Differences, for scale: edges are aggregated to unique (src, dst) pairs
with integer multiplicities; the exact apply decomposes the integer
vector into 30-bit limbs and accumulates each limb with numpy int64
(per-destination totals bounded by total-edges * 2^30 < 2^63, so no
overflow), then reassembles exact Python integers before taking ratios.
Usage: lam_strip18.py m flavor [passes]
Appends to lam_strip_brackets18.txt.
"""
import sys
import numpy as np
from fractions import Fraction
from mpmath import mp, mpf, nstr

LIMB = 30
BASE = 1 << LIMB

def build(m, flavor):
    import os
    cpath = f"lam_cache_strip/{flavor}{m}_agg.npz"
    if os.path.exists(cpath):
        z = np.load(cpath)
        return int(z['n']), z['src'], z['dst'], z['cnt']
    FULL = (1 << m) - 1
    CH = [0, 0]
    for r in range(m):
        CH[r & 1] |= 1 << r
    CV = [FULL ^ CH[0], FULL ^ CH[1]]
    INT = FULL & ~1 & ~(1 << (m - 1))
    exempt = INT if flavor == 'free' else FULL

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
            covered = (((W << 1) | (W >> 1)) & FULL) | Wprev
            out.append((W, CV[p] & exempt & ~covered))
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
    n = len(states)
    ix = {s: i for i, s in enumerate(states)}
    print(f"m={m} {flavor}: {n} states; enumerating edges", flush=True)
    # accumulate multiplicities directly in a dict of int64 keys
    from collections import defaultdict
    agg = defaultdict(int)
    for i, st in enumerate(states):
        base = i * n
        for s1 in step(st, 0):
            for s2 in step(s1, 1):
                agg[base + ix[s2]] += 1
        if i % 1000 == 0:
            print(f"  state {i}/{n}, unique pairs so far {len(agg)}", flush=True)
    keys = np.fromiter(agg.keys(), dtype=np.int64, count=len(agg))
    cnt = np.fromiter(agg.values(), dtype=np.int64, count=len(agg))
    src = (keys // n).astype(np.int64)
    dst = (keys % n).astype(np.int64)
    total = int(cnt.sum())
    print(f"m={m} {flavor}: {len(agg)} unique pairs, {total} edges", flush=True)
    import os
    os.makedirs("lam_cache_strip", exist_ok=True)
    np.savez_compressed(cpath, n=n, src=src, dst=dst, cnt=cnt, total=total)
    return n, src, dst, cnt

def exact_apply(n, src, dst, cnt, vi):
    """w = M v exactly, via 30-bit limb decomposition and int64 bincount."""
    K = (max(vi).bit_length() // LIMB) + 1
    w_limbs = []
    rem = [int(x) for x in vi]
    for k in range(K):
        vk = np.array([x & (BASE - 1) for x in rem], dtype=np.int64)
        rem = [x >> LIMB for x in rem]
        wk = np.zeros(n, dtype=np.int64)
        np.add.at(wk, dst, cnt * vk[src])
        w_limbs.append(wk)
    w = [0] * n
    for k in range(len(w_limbs) - 1, -1, -1):
        col = w_limbs[k]
        for i in range(n):
            w[i] = (w[i] << LIMB) + int(col[i])
    return w

def run(m, flavor, passes=3, scale_digits=30):
    n, src, dst, cnt = build(m, flavor)
    total = int(cnt.sum())
    # float seed
    v = np.ones(n)
    lam = 0.0
    cf = cnt.astype(np.float64)
    for it in range(20000):
        w = np.bincount(dst, weights=cf * v[src], minlength=n)
        mx = w.max()
        w /= mx
        if it > 50 and abs(mx - lam) < 1e-11 * mx:
            break
        lam, v = mx, w
    print(f"m={m} {flavor}: float seed {lam:.15g} after {it} iters", flush=True)
    S = 10 ** scale_digits
    vi = [max(int(x * S), 1) for x in v.tolist()]
    lo = hi = None
    for p in range(passes):
        w = exact_apply(n, src, dst, cnt, vi)
        lo = min(Fraction(w[i], vi[i]) for i in range(n))
        hi = max(Fraction(w[i], vi[i]) for i in range(n))
        mxw = max(w)
        shift = mxw // S
        vi = [max(x // shift, 1) for x in w] if shift > 0 else w
        print(f"  pass {p}: rel width {float((hi-lo)/lo):.2e}", flush=True)
    mp.dps = scale_digits + 15
    lo_m = mpf(lo.numerator) / mpf(lo.denominator)
    hi_m = mpf(hi.numerator) / mpf(hi.denominator)
    root_lo = (lo_m ** (mpf(1) / m)) * (1 - mpf(10) ** -(scale_digits + 5))
    root_hi = (hi_m ** (mpf(1) / m)) * (1 + mpf(10) ** -(scale_digits + 5))
    rel = float((hi_m - lo_m) / lo_m)
    line = (f"m={m} {flavor} states={n} edges={total} "
            f"L_lo={nstr(lo_m, 25)} L_hi={nstr(hi_m, 25)} rel={rel:.1e} "
            f"root_lo={nstr(root_lo, 25)} root_hi={nstr(root_hi, 25)}")
    with open("lam_strip_brackets18.txt", "a") as f:
        f.write(line + "\n")
    print(line, flush=True)

if __name__ == "__main__":
    run(int(sys.argv[1]), sys.argv[2],
        int(sys.argv[3]) if len(sys.argv) > 3 else 3)
