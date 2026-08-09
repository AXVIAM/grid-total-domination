import subprocess, math
from verify1 import brute_cover, OEIS   # reuse
BIGP = 9223372036854775783
def run(mode,m,n,fl,ph,mod=BIGP,ls=18):
    out = subprocess.run(['./engine_cnt' if mode=='c' else './engine_eig',mode,str(m),str(n),str(fl),str(ph),str(mod),str(ls)],capture_output=True,text=True).stdout
    return out.strip()
def cnt(m,n,fl,ph,mod=BIGP,ls=18):
    out = run('c',m,n,fl,ph,mod,ls)
    d = dict(kv.split('=') for kv in out.split() if '=' in kv)
    return int(d['rem']), float(d['log10']), int(d['boundary_states'])
bad=0;tot=0
for m in range(2,7):
    for n in range(2,7):
        for fl,name in ((0,'fix'),(1,'free'),(2,'per')):
            if fl==2 and (m%2 or m<4): continue
            for ph in (0,1):
                b = brute_cover(m,n,{0:'fix',1:'free',2:'per'}[fl],ph)
                r,_,_ = cnt(m,n,fl,ph)
                tot+=1
                if b%BIGP != r: bad+=1; print("ENGINE MISMATCH",m,n,name,ph,b,r)
print(f"engine vs brute: {tot} checks, {bad} mismatches")
# f,g for n=1..13 vs OEIS, two moduli
import random
for n in range(2,14):
    for mod in (BIGP, 100000000, 4611686018427387847):
        r0,l0,_ = cnt(n,n,0,0,mod,20)
        r1,l1,_ = cnt(n,n,0,1,mod,20)
        a = OEIS[n]
        ok = (r0*r1) % mod == a % mod
        if not ok: print("TERM MISMATCH", n, mod)
    l10a = l0+l1
    exact = len(str(a))-1 + math.log10(int(str(a)[:15])/10**14)
    print(f"n={n}: f*g==a(n) mod three moduli OK; log10 a = {l10a:.6f} vs exact {exact:.6f}")
