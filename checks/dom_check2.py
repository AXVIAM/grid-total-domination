#!/usr/bin/env python3
"""Mertens-transfer sanity checks, efficient version (see dom_check.py doc).
Builds each (m, flavor) reachable state graph ONCE as an edge list; exact
integer counts and numpy power iteration both run on that edge list.
Float eigenvalues are fine here: orderings have wide gaps and Mertens'
published constant has 13 digits, well within double precision headroom
for a convergence CHECK (no certified claim made from floats)."""
import itertools
import numpy as np

MERTENS = 1.95475119540808

def build(m, flavor):
    FULL = (1 << m) - 1
    per = flavor == 'per'
    INT = FULL & ~1 & ~(1 << (m - 1))
    umask = INT if flavor == 'free' else FULL

    def vert(x):
        if per:
            return (((x << 1) | (x >> (m - 1))) | ((x >> 1) | ((x & 1) << (m - 1)))) & FULL
        return (((x << 1) & FULL) | (x >> 1))

    # precompute dom-mask for every possible next-column choice Sn
    DOM = [(Sn | vert(Sn)) for Sn in range(FULL + 1)]

    def succ(state):
        S, U = state
        out = []
        free = FULL & ~U
        X = free
        while True:
            Sn = U | X
            out.append((Sn, umask & ~(DOM[Sn] | S)))
            if X == 0:
                break
            X = (X - 1) & free
        return out

    seen = {(0, 0)}
    frontier = [(0, 0)]
    while frontier:
        nxt = []
        for st in frontier:
            for s2 in succ(st):
                if s2 not in seen:
                    seen.add(s2)
                    nxt.append(s2)
        frontier = nxt
    states = sorted(seen)
    ix = {s: i for i, s in enumerate(states)}
    src, dst = [], []
    for i, st in enumerate(states):
        for s2 in succ(st):
            src.append(i)
            dst.append(ix[s2])
    start = ix[(0, 0)]
    accept = [i for i, (S, U) in enumerate(states) if U == 0]
    return (len(states), np.array(src), np.array(dst), start, accept)

def count(graph, n_cols):
    n, src, dst, start, accept = graph
    v = [0] * n
    v[start] = 1
    for _ in range(n_cols):
        w = [0] * n
        for k in range(len(src)):
            w[dst[k]] += v[src[k]]
        v = w
    return sum(v[i] for i in accept)

def eig(graph, iters=20000, tol=1e-14):
    n, src, dst, start, accept = graph
    v = np.ones(n)
    lam = 0.0
    for it in range(iters):
        w = np.bincount(dst, weights=v[src], minlength=n)
        mx = w.max()
        w /= mx
        if it > 50 and abs(mx - lam) < tol * mx:
            break
        lam, v = mx, w
    return mx

def brute(m, n):
    V = [(r, t) for r in range(m) for t in range(n)]
    idx = {v: i for i, v in enumerate(V)}
    nb = []
    for (r, t) in V:
        mask = 1 << idx[(r, t)]
        for dr, dt in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            if (r + dr, t + dt) in idx:
                mask |= 1 << idx[(r + dr, t + dt)]
        nb.append(mask)
    return sum(1 for S in range(1 << len(V))
               if all(x & S for x in nb))

ok_all = True
print("== CHECK 1: DP vs brute force (fix) ==")
for m, n in ((2, 2), (2, 3), (3, 3), (3, 4), (4, 4)):
    g = build(m, 'fix')
    b, d = brute(m, n), count(g, n)
    ok = b == d
    ok_all &= ok
    print(f" {m}x{n}: brute={b} dp={d} match={ok}")

print("\n== CHECK 2: count-level squeeze + collar (exact integers) ==")
G = {}
for m in range(3, 11):
    for fl in ('fix', 'per', 'free'):
        G[(m, fl)] = build(m, fl)
for m in (3, 4, 5, 6):
    for n in (4, 6, 8):
        tf = count(G[(m, 'fix')], n)
        tp = count(G[(m, 'per')], n)
        tg = count(G[(m, 'free')], n)
        tf2 = count(G[(m + 2, 'fix')], n)
        ok1 = tf <= tp <= tg
        ok2 = tg <= tf2
        ok_all &= ok1 and ok2
        print(f" m={m} n={n}: fix={tf} per={tp} free={tg} fix(m+2)={tf2} "
              f"squeeze={ok1} collar={ok2}")

print("\n== CHECK 3+4: eigenvalue squeeze, collar, cylinder -> Mertens ==")
L = {}
for m in range(3, 11):
    lf = eig(G[(m, 'fix')])
    lp = eig(G[(m, 'per')])
    lg = eig(G[(m, 'free')])
    L[m] = (lf, lg)
    ok = lf <= lp <= lg
    ok_all &= ok
    cper = lp ** (1.0 / m)
    cfix = lf ** (1.0 / m)
    cfree = lg ** (1.0 / m)
    print(f" m={m:2d} states={G[(m,'fix')][0]}/{G[(m,'per')][0]}/{G[(m,'free')][0]}"
          f" ordered={ok}  c_fix={cfix:.10f} c_per={cper:.10f} c_free={cfree:.10f}"
          f"  err_per={cper - MERTENS:+.2e}")
for m in range(3, 9):
    ok = L[m][1] <= L[m + 2][0]
    ok_all &= ok
    print(f" collar m={m}: free={L[m][1]:.6f} <= fix(m+2)={L[m+2][0]:.6f}: {ok}")

print(f"\nALL CHECKS PASS: {ok_all}")
