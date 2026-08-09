"""Brute-force check of Howroyd's two-coverings decomposition for TOTAL
dominating sets of the n x n grid (A133793).
  a(n)  = # subsets S with every cell having a NEIGHBOR in S (open domination)
  f(n)  = # subsets X of WHITE cells s.t. every BLACK cell has a neighbor in X
  g(n)  = # subsets Y of BLACK cells s.t. every WHITE cell has a neighbor in Y
Claim: a(n) = f(n)*g(n); for even n*n, f=g so a(n) is a perfect square.
"""
import sys
def neighbors(n):
    N=[]
    for r in range(n):
        for c in range(n):
            n_=[]
            for dr,dc in ((1,0),(-1,0),(0,1),(0,-1)):
                rr,cc=r+dr,c+dc
                if 0<=rr<n and 0<=cc<n: n_.append(rr*n+cc)
            N.append(n_)
    return N

def a_direct(n, N):
    V=n*n; cnt=0
    for S in range(1<<V):
        ok=True
        for v in range(V):
            if not any((S>>u)&1 for u in N[v]): ok=False; break
        if ok: cnt+=1
    return cnt

def cover_count(n, N, chooser_white):
    # count subsets of CHOOSER color that cover all COVEREE color cells
    white=[v for v in range(n*n) if ((v//n)+(v%n))%2==0]
    black=[v for v in range(n*n) if ((v//n)+(v%n))%2==1]
    chooser = white if chooser_white else black
    coveree = black if chooser_white else white
    m=len(chooser); cidx={v:i for i,v in enumerate(chooser)}
    # for each coveree cell, bitmask over chooser-index of its neighbors
    masks=[]
    for v in coveree:
        mk=0
        for u in N[v]: mk|=1<<cidx[u]
        masks.append(mk)
    cnt=0
    for X in range(1<<m):
        if all(X & mk for mk in masks): cnt+=1
    return cnt

known={1:0,2:9,3:161,4:11236,5:3270375}
for n in range(1,6):
    N=neighbors(n)
    a=a_direct(n,N) if n<=4 else None
    f=cover_count(n,N,True); g=cover_count(n,N,False)
    prod=f*g
    k=known.get(n)
    sq = (n*n)%2==0
    line=f"n={n}: f={f} g={g} f*g={prod}"
    if a is not None: line+=f"  a_direct={a}"
    if k is not None: line+=f"  known={k}  {'MATCH' if prod==k else 'MISMATCH'}"
    if sq: line+=f"  [even board: f==g? {f==g}]"
    print(line, flush=True)
