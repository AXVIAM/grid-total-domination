from functools import lru_cache

def fib(k):
    a,b=0,1
    for _ in range(k): a,b=b,a+b
    return a
def lucas(k):
    a,b=2,1
    for _ in range(k): a,b=b,a+b
    return a

def reachable(m,flavor,phase=0):
    """BFS reachable states of the COMPOSED (two-column) operator from the empty
    state at virtual column -1 (states observed at odd t boundaries so composed lands
    at columns t = 1,3,5.. -> we take states after even numbers of single steps)."""
    def CH(t): return frozenset(r for r in range(m) if (r+t)%2==phase)
    def adj(r):
        if flavor=='per': return {(r-1)%m,(r+1)%m}
        s=set()
        if r>0: s.add(r-1)
        if r<m-1: s.add(r+1)
        return s
    def step(states,t):
        cht=CH(t); covt=frozenset(range(m))-cht
        out=set()
        for (W,P) in states:
            rest=sorted(cht-P)
            for bits in range(1<<len(rest)):
                Y=set(P)
                for i,r in enumerate(rest):
                    if bits>>i&1: Y.add(r)
                Pp=set()
                for r in covt:
                    if flavor=='free' and (r==0 or r==m-1): continue
                    if r in W: continue
                    if adj(r)&Y: continue
                    Pp.add(r)
                out.add((frozenset(Y),frozenset(Pp)))
        return out
    seen=set(); cur={(frozenset(),frozenset())}
    t=0
    # apply composed steps until closure (track states at even single-step counts >=2)
    reach=set()
    frontier={(frozenset(),frozenset())}
    while True:
        nxt = step(step(frontier,t),t+1)
        t+=2
        new = nxt - reach
        if not new and t>4: break
        reach |= nxt
        frontier = nxt
        if t>60: break
    return reach

def check_char(m,flavor,states,phase=0):
    """characterization: pairs (W,P), W subset of one parity class, P of the other,
       no row of P adjacent to a row of W (path or cycle adjacency);
       free: P also avoids rows 0,m-1"""
    def adj(r):
        if flavor=='per': return {(r-1)%m,(r+1)%m}
        s=set()
        if r>0: s.add(r-1)
        if r<m-1: s.add(r+1)
        return s
    # determine parity of chooser class at the boundary columns reached (t even single steps:
    # last selected column t means CH(t-1)... just infer from states)
    ok=True
    for (W,P) in states:
        if any((a in W) for r in P for a in adj(r)): ok=False
    return ok

print("=== Theorem 4 (state counts) & Remark 5 ===")
for m in range(1,11):
    st = reachable(m,'fix')
    exp = fib(m+2)
    print(f"fix m={m}: reachable={len(st)} F(m+2)={exp} {'OK' if len(st)==exp else 'FAIL'} char={'OK' if check_char(m,'fix',st) else 'FAIL'}")
for m in (4,6,8,10):
    st = reachable(m,'per')
    exp = lucas(m)
    print(f"per m={m}: reachable={len(st)} L(m)={exp} {'OK' if len(st)==exp else 'FAIL'} char={'OK' if check_char(m,'per',st) else 'FAIL'}")
print("--- free strip (Remark 5) ---")
for m in range(2,11):
    for phase in (0,1):
        st = reachable(m,'free',phase)
        n=len(st)
        if m%2==0:
            exp=fib(m+1); tag=f"F(m+1)={exp}"
        else:
            # phase determines whether exempt rows (0,m-1 -> rows 1,m 1-indexed, both parity of r=0: even)
            # exempt rows are coveree rows or chooser rows depending on phase & column parity...
            exp=None; tag="F(m)=%d or F(m+2)=%d"%(fib(m),fib(m+2))
        print(f"free m={m} phase={phase}: reachable={n}  [{tag}]")
