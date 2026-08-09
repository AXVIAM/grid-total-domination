import numpy as np, itertools
def dom_brute(m,n,flavor):
    """count dominating sets of P_m x P_n / C_m x P_n (flavor fix/free/per).
       free: rows 0,m-1 exempt from needing domination"""
    V=[(r,t) for r in range(m) for t in range(n)]
    idx={v:i for i,v in enumerate(V)}
    need=[]
    for (r,t) in V:
        if flavor=='free' and (r==0 or r==m-1): continue
        mask=1<<idx[(r,t)]
        for dr,dt in ((1,0),(-1,0),(0,1),(0,-1)):
            rr,tt=r+dr,t+dt
            if flavor=='per': rr%=m
            if 0<=rr<m and 0<=tt<n: mask|=1<<idx[(rr,tt)]
        need.append(mask)
    return sum(1 for S in range(1<<len(V)) if all(S&mk for mk in need))

def dom_transfer(m,n,flavor):
    """domination transfer: state (W,P): W=selection of last column, P=not-yet-dominated rows.
       step: Y superset of P; P' = rows not in N[Y] and not in W (free: minus exempt rows)."""
    def Nclosed(Y):
        s=set(Y)
        for r in Y:
            if flavor=='per': s|={(r-1)%m,(r+1)%m}
            else:
                if r>0: s.add(r-1)
                if r<m-1: s.add(r+1)
        return s
    rows=frozenset(range(m))
    states={(frozenset(),frozenset()):1}
    for t in range(n):
        new={}
        for (W,P),c in states.items():
            rest=sorted(rows-P)
            for bits in range(1<<len(rest)):
                Y=set(P)
                for i,r in enumerate(rest):
                    if bits>>i&1: Y.add(r)
                NY=Nclosed(Y)
                Pp=set()
                for r in rows:
                    if flavor=='free' and (r==0 or r==m-1): continue
                    if r in NY or r in W: continue
                    Pp.add(r)
                key=(frozenset(Y),frozenset(Pp))
                new[key]=new.get(key,0)+c
        states=new
    return sum(c for (W,P),c in states.items() if not P)

print("=== domination transfer vs brute ===")
bad=0
for m in range(1,5):
    for n in range(1,5):
        for fl in ('fix','free','per'):
            if fl=='per' and m<3: continue
            b=dom_brute(m,n,fl); tr=dom_transfer(m,n,fl)
            if b!=tr: bad+=1; print("MISMATCH",m,n,fl,b,tr)
print("0 mismatches" if bad==0 else f"{bad} mismatches")

print("\n=== domination state counts: cyclic (claim 3,7,15,35,83,...) and path (A001333: 3,7,17,41,99) ===")
def dom_states(m,cyclic):
    cnt=0
    for Wb in range(1<<m):
        W={r for r in range(m) if Wb>>r&1}
        NY=set(W)
        for r in W:
            if cyclic: NY|={(r-1)%m,(r+1)%m}
            else:
                if r>0: NY.add(r-1)
                if r<m-1: NY.add(r+1)
        free=m-len(NY)
        cnt+=2**free
    return cnt
print("cyclic:", [dom_states(m,True) for m in range(1,8)])
print("path:  ", [dom_states(m,False) for m in range(1,8)])

print("\n=== domination cylinder eigenvalue, width 10 (Mertens comparison) ===")
def dom_cyl_eigen(m):
    # build reachable states via BFS then power iteration
    rows=list(range(m))
    def NclosedMask(Y):
        s=Y
        for r in range(m):
            if Y>>r&1: s|=1<<((r-1)%m)|1<<((r+1)%m)
        return s
    # states as (Wmask,Pmask)
    from collections import defaultdict
    start=(0,0)
    seen={start}; frontier=[start]
    trans=defaultdict(list)
    while frontier:
        nf=[]
        for (W,P) in frontier:
            rest=[r for r in range(m) if not (P>>r&1)]
            for bits in range(1<<len(rest)):
                Y=P
                for i,r in enumerate(rest):
                    if bits>>i&1: Y|=1<<r
                NY=NclosedMask(Y)
                Pp=0
                for r in range(m):
                    if not (NY>>r&1) and not (W>>r&1): Pp|=1<<r
                key=(Y,Pp)
                trans[(W,P)].append(key)
                if key not in seen:
                    seen.add(key); nf.append(key)
        frontier=nf
    idx={s:i for i,s in enumerate(sorted(seen))}
    N=len(seen)
    import numpy as np
    M=np.zeros((N,N))
    for s,outs in trans.items():
        for o in outs: M[idx[o],idx[s]]+=1
    v=np.ones(N)
    lam=0
    for it in range(3000):
        w=M@v
        lam=w.max()
        v=w/lam
    # CW bounds
    w=M@v
    r=w/v
    return N, r.min(), r.max()
N,lo,hi=dom_cyl_eigen(10)
print(f"width 10: states={N}, Lambda in [{lo:.12f},{hi:.12f}], Lambda^(1/10) in [{lo**0.1:.12f},{hi**0.1:.12f}]")
print("paper claims 1.9547511951, Mertens 1.9547511954080(8)")
