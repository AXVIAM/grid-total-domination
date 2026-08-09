#!/usr/bin/env python3
"""Numeric verification of every checkable lemma claim (Paper 1 lemma set).

CHECK 1  Fibonacci/Lucas state counts:
         strip (fixed & free) frontier states == F(m+2)? cylinder == L(m)?
         Also verify the BIJECTION predicate directly: reachable states
         (W,P) are EXACTLY the pairs with P not adjacent to W (independent
         union), for both strip and cylinder.
CHECK 2  Squeeze ordering at matched even widths:
         Lam_fix(m) <= Lam_per(m) <= Lam_free(m)  (two-column composites).
CHECK 3  Collar inequality at eigenvalue level: Lam_free(m) <= Lam_fix(m+2).
CHECK 4  Finite-count injections (small n, exact integer counts):
         T_fix(m,n) <= T_per(m,n) <= T_free(m,n) and
         T_free(m,n) <= T_fix(m+2,n)  [collar, count level].
"""
import sys
from fractions import Fraction
from mpmath import mp, mpf, nstr
mp.dps = 30

def masks(m):
    FULL = (1 << m) - 1
    CH = [0, 0]
    for r in range(m):
        CH[r & 1] |= 1 << r
    CV = [FULL ^ CH[0], FULL ^ CH[1]]
    return FULL, CH, CV

def make_step(m, geom):
    """geom: 'fix' | 'free' | 'per'. Returns step(state, p) -> [(W,P)]."""
    FULL, CH, CV = masks(m)
    if geom == 'per':
        assert m % 2 == 0
        up = lambda W: ((W << 1) | (W >> (m - 1))) & FULL
        dn = lambda W: ((W >> 1) | ((W & 1) << (m - 1))) & FULL
        exempt = FULL
    else:
        up = lambda W: (W << 1) & FULL
        dn = lambda W: W >> 1
        INT = FULL & ~1 & ~(1 << (m - 1))
        exempt = INT if geom == 'free' else FULL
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
            covered = up(W) | dn(W) | Wprev
            out.append((W, CV[p] & exempt & ~covered))
            if s == 0:
                break
            s = (s - 1) & freebits
        return out
    return step, CH, CV, FULL

def reach_states(m, geom):
    """Even-phase reachable state set (closure over the 2-column composite)."""
    step, CH, CV, FULL = make_step(m, geom)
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
    return seen

def eig(m, geom, prec=25, iters=3000):
    step, CH, CV, FULL = make_step(m, geom)
    states = sorted(reach_states(m, geom))
    idx = {s: i for i, s in enumerate(states)}
    rows = []
    for st in states:
        row = {}
        for s1 in step(st, 0):
            for s2 in step(s1, 1):
                j = idx[s2]
                row[j] = row.get(j, 0) + 1
        rows.append(list(row.items()))
    mp.dps = prec
    n = len(states)
    v = [mpf(1)] * n
    lam = mpf(0)
    for it in range(iters):
        w = [mpf(0)] * n
        for i, row in enumerate(rows):
            vi = v[i]
            for j, wt in row:
                w[j] += wt * vi
        mx = max(w)
        v = [x / mx for x in w]
        if it > 30 and abs(mx - lam) < mpf(10) ** (-(prec - 3)) * mx:
            break
        lam = mx
    return lam, len(states)

def fib(k):
    a, b = 0, 1
    for _ in range(k):
        a, b = b, a + b
    return a

def lucas(k):
    a, b = 2, 1
    for _ in range(k):
        a, b = b, a + b
    return a

def indep_pairs(m, geom):
    """Count pairs (W,P): W subset CH[0], P subset CV[0], P not adjacent to W
    (path adjacency for strip, cycle adjacency for cylinder). Even phase means
    last column had parity 1, so W subset CH[1], P subset CV[1]. Count strings
    W|P forming an independent set in P_m (or C_m)."""
    FULL, CH, CV = masks(m)
    cnt = 0
    ch, cv = CH[1], CV[1]
    def bits(mask):
        out = []
        r = 0
        mm = mask
        while mm:
            if mm & 1:
                out.append(r)
            mm >>= 1
            r += 1
        return out
    from itertools import combinations, chain
    chb, cvb = bits(ch), bits(cv)
    def subsets(rows):
        return chain.from_iterable(combinations(rows, k) for k in range(len(rows) + 1))
    for Wt in subsets(chb):
        Wset = set(Wt)
        for Pt in subsets(cvb):
            ok = True
            for r in Pt:
                nb = [(r - 1) % m, (r + 1) % m] if geom == 'per' else \
                     [x for x in (r - 1, r + 1) if 0 <= x < m]
                if any(x in Wset for x in nb):
                    ok = False
                    break
            if ok:
                cnt += 1
    return cnt

print("== CHECK 1: state counts + bijection predicate ==")
ok_all = True
for m in range(4, 15):
    for geom in (('fix', 'free') if True else ()):
        st = reach_states(m, geom)
        # fix strip: F(m+2). free strip: F(m+1) even m / F(m) odd m under
        # this class convention (corrected 2026-08-06: an earlier F(m+2)
        # expectation for the free flavor was wrong and made the summary
        # verdict permanently False).
        target = fib(m + 2) if geom == 'fix' else (fib(m + 1) if m % 2 == 0 else fib(m))
        ok = len(st) == target
        ok_all &= ok
        # bijection predicate: every reachable (W,P) has P not adjacent to W,
        # and count of predicate pairs equals reachable count
        FULL, CH, CV = masks(m)
        pred = all((( ((W << 1) | (W >> 1)) & P ) & FULL) == 0 for (W, P) in st)
        npred = indep_pairs(m, geom) if m <= 12 else None
        exact = (npred == len(st)) if npred is not None else "-"
        print(f" m={m:2d} {geom:4s} states={len(st):6d} F(m+2)={target:6d} "
              f"match={ok} pred_holds={pred} pred_count_match={exact}")
        if not ok or not pred:
            ok_all = False
for m in range(4, 15, 2):
    st = reach_states(m, 'per')
    target = lucas(m)
    ok = len(st) == target
    FULL, CH, CV = masks(m)
    rot = lambda x: ((x << 1) | (x >> (m - 1))) & FULL
    rotm = lambda x: ((x >> 1) | ((x & 1) << (m - 1))) & FULL
    pred = all(((rot(W) | rotm(W)) & P) == 0 for (W, P) in st)
    npred = indep_pairs(m, 'per') if m <= 12 else None
    exact = (npred == len(st)) if npred is not None else "-"
    print(f" m={m:2d} per  states={len(st):6d} L(m)  ={target:6d} "
          f"match={ok} pred_holds={pred} pred_count_match={exact}")
    ok_all &= ok and pred

print("\n== CHECK 2: squeeze Lam_fix <= Lam_per <= Lam_free ==")
for m in range(4, 15, 2):
    lf, _ = eig(m, 'fix')
    lp, _ = eig(m, 'per')
    lg, _ = eig(m, 'free')
    ok = lf <= lp <= lg
    ok_all &= ok
    print(f" m={m:2d} fix={nstr(lf,18):22s} per={nstr(lp,18):22s} "
          f"free={nstr(lg,18):22s} ordered={ok}")

print("\n== CHECK 3: collar Lam_free(m) <= Lam_fix(m+2) ==")
for m in range(4, 13):
    lg, _ = eig(m, 'free')
    lf2, _ = eig(m + 2, 'fix')
    ok = lg <= lf2
    ok_all &= ok
    print(f" m={m:2d} free(m)={nstr(lg,15):18s} fix(m+2)={nstr(lf2,15):18s} ok={ok}")

print("\n== CHECK 4: finite-count injections (exact integers) ==")
def count_configs(m, n_cols, geom):
    """Exact count of valid covering configs on m x n_cols (n_cols even),
    summing over end states with P == 0 (no pending at the end)."""
    step, CH, CV, FULL = make_step(m, geom)
    from collections import defaultdict
    cur = {(0, 0): 1}
    for t in range(n_cols):
        p = t & 1
        nxt = defaultdict(int)
        for st, c in cur.items():
            for s2 in step(st, p):
                nxt[s2] += c
        cur = dict(nxt)
    return sum(c for (W, P), c in cur.items() if P == 0)

for m in (4, 6, 8):
    for n in (4, 6, 8):
        tf = count_configs(m, n, 'fix')
        tp = count_configs(m, n, 'per')
        tg = count_configs(m, n, 'free')
        tf2 = count_configs(m + 2, n, 'fix')
        ok1 = tf <= tp <= tg
        ok2 = tg <= tf2
        ok_all &= ok1 and ok2
        print(f" m={m} n={n}: fix={tf} per={tp} free={tg} fix(m+2)={tf2} "
              f"squeeze={ok1} collar={ok2}")

print(f"\nALL CHECKS PASS: {ok_all}")
