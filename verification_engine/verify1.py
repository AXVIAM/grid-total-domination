import itertools, sys
from functools import lru_cache

OEIS = {1:0,2:9,3:161,4:11236,5:3270375,6:3416753209,7:13057656650476,
        8:183641258024619409,9:9467975365082755623313,10:1790666611784474236947695716,
        11:1242439796942800308861023912760955,12:3162387266575455438028580027523664208409,
        13:29528027257213781096968410946112929405583355140}

def brute_tds(n):
    """direct count of total dominating sets of P_n x P_n"""
    V = [(r,c) for r in range(n) for c in range(n)]
    idx = {v:i for i,v in enumerate(V)}
    nbrs = []
    for (r,c) in V:
        mask = 0
        for dr,dc in ((1,0),(-1,0),(0,1),(0,-1)):
            if 0<=r+dr<n and 0<=c+dc<n: mask |= 1<<idx[(r+dr,c+dc)]
        nbrs.append(mask)
    cnt = 0
    for S in range(1<<len(V)):
        ok = True
        for i in range(len(V)):
            if not (S & nbrs[i]): ok=False; break
        if ok: cnt += 1
    return cnt

def brute_fg(n):
    """f(n): subsets W of one class s.t. every other-class vertex has neighbor in W (both phases)"""
    res = []
    for phase in (0,1):
        ch = [(r,c) for r in range(n) for c in range(n) if (r+c)%2==phase]
        cov = [(r,c) for r in range(n) for c in range(n) if (r+c)%2!=phase]
        chidx = {v:i for i,v in enumerate(ch)}
        need = []
        for (r,c) in cov:
            mask=0
            for dr,dc in ((1,0),(-1,0),(0,1),(0,-1)):
                if (r+dr,c+dc) in chidx: mask |= 1<<chidx[(r+dr,c+dc)]
            need.append(mask)
        cnt=0
        for S in range(1<<len(ch)):
            if all(S&mk for mk in need): cnt+=1
        res.append(cnt)
    return res

print("=== decomposition check (Lemma 1) vs OEIS ===")
for n in range(1,7):
    f,g = brute_fg(n)
    a = f*g
    direct = brute_tds(n) if n<=4 else None
    ok = (a==OEIS[n]) and (direct is None or direct==OEIS[n])
    print(f"n={n}: f={f} g={g} f*g={a} OEIS={OEIS[n]} direct={direct} match={ok} f==g? {f==g}")

def brute_cover(m,n,flavor,phase=0):
    """count configs C of choosers of m x n strip covering all required coverees."""
    ch = [(r,t) for r in range(m) for t in range(n) if (r+t)%2==phase]
    cov = [(r,t) for r in range(m) for t in range(n) if (r+t)%2!=phase]
    chidx = {v:i for i,v in enumerate(ch)}
    need=[]
    for (r,t) in cov:
        if flavor=='free' and (r==0 or r==m-1): continue
        mask=0
        for dr,dt in ((1,0),(-1,0),(0,1),(0,-1)):
            rr,tt = r+dr,t+dt
            if flavor=='per': rr%=m
            if 0<=rr<m and 0<=tt<n and (rr,tt) in chidx: mask |= 1<<chidx[(rr,tt)]
        need.append(mask)
    cnt=0
    for S in range(1<<len(ch)):
        if all(S&mk for mk in need): cnt+=1
    return cnt

def transfer_count(m,n,flavor,phase=0,return_states=False):
    """the paper's literal single-column transition rule; returns N_x(m,n)"""
    def CH(t): return frozenset(r for r in range(m) if (r+t)%2==phase)
    def adj(r):
        if flavor=='per': return {(r-1)%m,(r+1)%m}
        s=set()
        if r>0: s.add(r-1)
        if r<m-1: s.add(r+1)
        return s
    states = {(frozenset(),frozenset()):1}
    hist=[dict(states)]
    for t in range(n):
        cht = CH(t); covt = frozenset(range(m))-cht
        new = {}
        for (W,P),c in states.items():
            assert P <= cht, (m,n,flavor,phase,t,W,P)
            rest = sorted(cht - P)
            for bits in range(1<<len(rest)):
                Y = set(P)
                for i,r in enumerate(rest):
                    if bits>>i & 1: Y.add(r)
                Pp = set()
                for r in covt:
                    if flavor=='free' and (r==0 or r==m-1): continue
                    if r in W: continue
                    if adj(r) & Y: continue
                    Pp.add(r)
                key = (frozenset(Y),frozenset(Pp))
                new[key] = new.get(key,0)+c
        states = new
        hist.append(dict(states))
    total = sum(c for (W,P),c in states.items() if not P)
    if return_states: return total,hist
    return total

print("\n=== transfer rule vs brute force, all flavors, both phases, even+odd sizes ===")
bad=0; nchk=0
for m in range(1,7):
    for n in range(1,7):
        for flavor in ('fix','free','per'):
            if flavor=='per' and (m%2 or m<4): continue
            for phase in (0,1):
                b = brute_cover(m,n,flavor,phase)
                tct = transfer_count(m,n,flavor,phase)
                nchk+=1
                if b!=tct:
                    bad+=1; print(f"MISMATCH m={m} n={n} {flavor} ph={phase}: brute={b} transfer={tct}")
print(f"{nchk} transfer-vs-brute checks, {bad} mismatches")

print("\n=== class symmetry (Lemma 3): even m, both phases equal ===")
bad=0
for m in (2,4,6):
    for n in (2,3,4,5):
        for flavor in ('fix','free','per'):
            if flavor=='per' and m<4: continue
            c0=brute_cover(m,n,flavor,0); c1=brute_cover(m,n,flavor,1)
            if c0!=c1: bad+=1; print(f"class-sym FAIL m={m},n={n},{flavor}: {c0} vs {c1}")
print("class symmetry checks:", "OK" if bad==0 else f"{bad} FAIL")
