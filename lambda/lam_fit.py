#!/usr/bin/env python3
"""Damped-cosine error model for the cylinder estimator.

Model: c2(m) = lambda + Re(C z^m), z = rho e^{i w} the subdominant/dominant
eigenvalue ratio signature. Then e(m)=c2(m)-lambda obeys, in steps of 2,
   e(m+4) = p e(m+2) - q e(m),  p = 2 Re(z^2), q = |z|^4.
Substituting e = c - lambda gives a LINEAR system in (p, q, u):
   c(m+4) = p c(m+2) - q c(m) + u,   u = lambda (1 - p + q).
Solve exactly from consecutive points; recover lambda = u/(1-p+q),
rho = q^(1/4), w from cos 2w = p/(2 rho^2); A, phi from two residuals.
Validate by PREDICTING held-out widths. All arithmetic mpmath 60 dps.
"""
from mpmath import mp, mpf, matrix, lu_solve, cos, acos, sqrt, pi, atan2, nstr

mp.dps = 60

C2 = {
 8:  mpf("1.91531646324108263875668522228127436559418769"),
 10: mpf("1.91531659258882968065635150217038876003578717"),
 12: mpf("1.9153166760407351086280371830265678459039526"),
 14: mpf("1.91531667425974898724212889176194558629306533"),
 16: mpf("1.91531667411154272565631682820460155248863073"),
 18: mpf("1.91531667411828568482605816340571134686427888"),
 20: mpf("1.9153166741185332003548870214800295377241321"),
 22: mpf("1.91531667411851094347790930371704605882761795"),
 24: mpf("1.91531667411851070897264382394647686233705096"),
 26: mpf("1.91531667411851077488240514776225697978412146"),
}

def solve_from(ms):
    """ms = 5 consecutive even widths; 3 linear eqs in (p,q,u)."""
    A = matrix(3, 3); b = matrix(3, 1)
    for r in range(3):
        m = ms[r]
        A[r,0] = C2[m+2]; A[r,1] = -C2[m]; A[r,2] = mpf(1)
        b[r]   = C2[m+4]
    p, q, u = lu_solve(A, b)
    lam = u / (1 - p + q)
    return p, q, lam

for base in ([14,16,18,20,22], [16,18,20,22,24], [18,20,22,24,26]):
    p, q, lam = solve_from(base)
    rho = q ** mpf("0.25")
    c2w = p / (2 * rho**2)          # cos(2w)
    w = acos(max(min(c2w, mpf(1)), mpf(-1))) / 2
    print(f"base m={base[0]}..{base[0]+8}:")
    print(f"  lambda_model = {nstr(lam, 30)}")
    print(f"  rho (per width step 1) = {nstr(rho, 10)}  => decay x{nstr(1/rho**2,6)} per even step")
    print(f"  omega = {nstr(w, 10)} rad => period {nstr(2*pi/w, 8)} widths")

# use the last window as the model; recover A, phi from residuals m=22,24
p, q, lam = solve_from([18,20,22,24,26])
rho = q ** mpf("0.25")
w = acos(p / (2 * rho**2)) / 2
import mpmath
e22 = C2[22] - lam; e24 = C2[24] - lam
# e(m) = A rho^m cos(w m + phi): two equations
# solve via linear combo: e(m) = X rho^m cos(wm) + Y rho^m sin(wm)
M = matrix(2,2)
M[0,0] = rho**22 * cos(w*22); M[0,1] = rho**22 * mpmath.sin(w*22)
M[1,0] = rho**24 * cos(w*24); M[1,1] = rho**24 * mpmath.sin(w*24)
bv = matrix([e22, e24])
X, Y = lu_solve(M, bv)
Aamp = sqrt(X*X + Y*Y); phi = atan2(-Y, X)
print(f"\nA = {nstr(Aamp, 8)}, phi = {nstr(phi, 8)}")

def model(m):
    return lam + Aamp * rho**m * cos(w*m + phi)

print("\nvalidation: predicted vs actual residual (e = c2 - lambda_model)")
print("  m   e_actual        e_model         ratio")
for m in sorted(C2):
    ea = C2[m] - lam
    em = model(m) - lam
    r = ea/em if em != 0 else mpf(0)
    print(f" {m:3d}  {nstr(ea, 4):>14s}  {nstr(em, 4):>14s}  {nstr(r, 6)}")

# headline numbers for the paper
print(f"\nlambda_model      = {nstr(lam, 32)}")
print(f"|e(26)| actual    = {nstr(abs(C2[26]-lam), 4)}")
print(f"|e(28)| predicted = {nstr(abs(model(28)-lam), 4)}")
print(f"envelope decay per +2 width: x{nstr(rho**2, 8)}")
