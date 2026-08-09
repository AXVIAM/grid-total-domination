from mpmath import mp, mpf, pslq, log, sqrt, pi, nstr
mp.dps=40
lam16 = mpf('1.915316674118510')
lam12 = mpf('1.91531667412')
lam19 = mpf('1.915316674118510774')

# cautionary cubic
def P(x): return 2558 - 1265*x + 80*x**2 - 61*x**3
print("residual of 2558-1265x+80x^2-61x^3:")
print("  at 12-digit value:", nstr(P(lam12),3), " (paper: 3e-11)")
print("  at 16-digit value:", nstr(P(lam16),3), " (paper: 2.5e-9)")

# does PSLQ at ~12 digits actually find that relation?
mp.dps=30
for d,bound in ((2,10**5),(3,5623),(4,10**3)):
    vec=[lam16**k for k in range(d+1)]
    r = pslq(vec, tol=mpf(10)**-16, maxcoeff=bound, maxsteps=200000)
    print(f"PSLQ deg {d} on 16-digit value, maxcoeff {bound}: {r}")
# logs
vec=[log(lam16),log(2),log(3),log(5),log(7),log(pi)]
print("PSLQ log-family, maxcoeff 200:", pslq(vec,tol=mpf(10)**-16,maxcoeff=200,maxsteps=200000))
vec=[lam16,mpf(1),sqrt(2),sqrt(3),sqrt(5)]
print("PSLQ surd-family, maxcoeff 200:", pslq(vec,tol=mpf(10)**-16,maxcoeff=200,maxsteps=200000))
# at 12 digits: reproduce the specimen
vec=[lam12**k for k in range(4)]
r = pslq(vec, tol=mpf(10)**-11, maxcoeff=10**4, maxsteps=200000)
print("PSLQ deg 3 on 12-digit value:", r, " (paper's specimen: [2558,-1265,80,-61])")
