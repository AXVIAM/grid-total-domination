#!/usr/bin/env python3
"""Independent validation of the covering transfer operators.

Brute force: enumerate ALL subsets of the chooser cells of the m x n
strip (or cylinder) directly, test the covering predicate cell by cell
from the graph definition, and count valid configurations per flavor.
This shares NO code with the transfer machinery: no frontier states, no
transition rule, no step function. Compare against transfer counts
computed by the paper's transition rule (reimplemented here compactly,
as in lam_lemma_check.py).

Flavors: fix (all coverees covered), free (rows 0 and m-1 exempt),
per (cylinder: row adjacency cyclic, all covered; even m).
Class convention: choosers are cells with (r+t) even.
"""
from itertools import combinations, chain

def brute(m, n, flavor):
    per = flavor == 'per'
    choosers = [(r, t) for r in range(m) for t in range(n) if (r + t) % 2 == 0]
    coverees = [(r, t) for r in range(m) for t in range(n) if (r + t) % 2 == 1]
    if flavor == 'free':
        coverees = [(r, t) for (r, t) in coverees if 0 < r < m - 1]
    def nbrs(r, t):
        out = []
        for dr, dt in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            rr, tt = r + dr, t + dt
            if per and dt == 0:
                rr %= m
            if 0 <= rr < m and 0 <= tt < n:
                out.append((rr, tt))
        return out
    NB = {c: set(nbrs(*c)) for c in coverees}
    cnt = 0
    for k in range(len(choosers) + 1):
        for sub in combinations(choosers, k):
            s = set(sub)
            if all(NB[c] & s for c in coverees):
                cnt += 1
    return cnt

def transfer(m, n, flavor):
    """Counts via the paper's transition rule (frontier DP)."""
    FULL = (1 << m) - 1
    per = flavor == 'per'
    INT = FULL & ~1 & ~(1 << (m - 1))
    exempt = INT if flavor == 'free' else FULL
    def vert(x):
        if per:
            return (((x << 1) | (x >> (m - 1))) | ((x >> 1) | ((x & 1) << (m - 1)))) & FULL
        return ((x << 1) & FULL) | (x >> 1)
    from collections import defaultdict
    cur = {(0, 0): 1}
    for t in range(n):
        ch = 0
        for r in range(m):
            if (r + t) % 2 == 0:
                ch |= 1 << r
        cv = FULL ^ ch
        nxt = defaultdict(int)
        for (W, P), c in cur.items():
            if P & ~ch:
                continue
            freebits = ch & ~P
            s = freebits
            while True:
                Y = s | P
                covered = vert(Y) | W
                nxt[(Y, cv & exempt & ~covered)] += c
                if s == 0:
                    break
                s = (s - 1) & freebits
        cur = dict(nxt)
    return sum(c for (W, P), c in cur.items() if P == 0)

ok = True
print("flavor  m  n   brute  transfer  match")
for flavor in ('fix', 'free', 'per'):
    for m in (4, 5, 6):
        if flavor == 'per' and m % 2:
            continue
        for n in (3, 4, 5, 6):
            b = brute(m, n, flavor)
            t = transfer(m, n, flavor)
            good = b == t
            ok &= good
            print(f"{flavor:5s} {m:3d} {n:2d} {b:7d} {t:9d}  {good}")
print("ALL MATCH:", ok)
