"""Fast covering DP for the two-coverings decomposition of A133793.
cover_dp(n, parity) = # subsets of the chooser-color (cells with (r+c)%2==parity)
such that every coveree-color cell has a chosen neighbor. Row-by-row transfer.
a(n) = cover_dp(n,0) * cover_dp(n,1).  Validated vs brute f,g and known a(n).
"""
import sys
from collections import defaultdict

def cover_dp(n, parity, report=False):
    def ccols(r): return [c for c in range(n) if (r+c)%2==parity]      # chooser cols
    def vcols(r): return [c for c in range(n) if (r+c)%2!=parity]      # coveree cols
    dp={(0,0):1}   # (Wprev, Pprev) after virtual row -1
    peak=1
    for r in range(n):
        ndp=defaultdict(int)
        cc=ccols(r); vc=vcols(r)
        subs=[]
        for mi in range(1<<len(cc)):
            W=0
            for i,c in enumerate(cc):
                if (mi>>i)&1: W|=1<<c
            subs.append(W)
        for (Wprev,Pprev),cnt in dp.items():
            for W in subs:
                # pending coveree in row r-1 need their down-neighbor (r,c) chosen now
                if Pprev & ~W:            # any pending column not covered below -> invalid
                    continue
                P=0
                for c in vc:
                    up = (Wprev>>c)&1
                    left = (W>>(c-1))&1 if c-1>=0 else 0
                    right= (W>>(c+1))&1 if c+1<n else 0
                    if not (up or left or right): P|=1<<c
                ndp[(W,P)]+=cnt
        dp=ndp
        if len(dp)>peak: peak=len(dp)
        if report: print(f"    r={r} states={len(dp)}",flush=True)
    if report: print(f"  peak={peak}")
    return sum(cnt for (W,P),cnt in dp.items() if P==0)

if __name__=="__main__":
    known={1:0,2:9,3:161,4:11236,5:3270375,6:3416753209,7:13057656650476,
           8:183641258024619409}
    brute_fg={1:(2,0),2:(3,3),3:(23,7),4:(106,106),5:(3375,969)}
    nmax=int(sys.argv[1]) if len(sys.argv)>1 else 8
    for n in range(1,nmax+1):
        f=cover_dp(n,0); g=cover_dp(n,1); prod=f*g
        line=f"n={n}: f={f} g={g} a=f*g={prod}"
        if n in brute_fg:
            bf,bg=brute_fg[n]; line+=f"  brute(f,g)=({bf},{bg}) {'OK' if (f,g)==(bf,bg) else 'MISMATCH'}"
        if n in known:
            line+=f"  known={known[n]} {'MATCH' if prod==known[n] else 'MISMATCH'}"
        print(line, flush=True)
