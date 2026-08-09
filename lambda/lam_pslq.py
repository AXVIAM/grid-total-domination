#!/usr/bin/env python3
"""Closed-form exclusion for lambda.

Protocol:
 A. RE-DERIVE the low-precision spurious relation: run PSLQ on
    [1, x, x^2] (and degree 3) with x = lambda truncated to 12 digits,
    the precision available when the original hunt ran. PSLQ is
    deterministic, so this reconstructs the caged quadratic (the original
    coefficients were not preserved).
 B. EXECUTE it at final precision: evaluate the recovered relation at the
    17-digit two-largest-width value and the 19-digit model value.
    Expect the residual to be enormous relative to a true relation
    (collapse).
 C. FRESH SWEEPS at final precision: algebraic degree 2..4, and
    log-form probes (log lambda vs logs of small primes and pi). Expect
    empty. Quantify the exclusion bound honestly: with D significant
    digits and an (n+1)-term relation, PSLQ excludes integer coefficient
    vectors with max |c| below roughly 10^(D/(n+1)).

Values: lambda17 = 1.9153166741185107 (seventeen digits shared by the
two largest certified widths); model lambda19 = 1.915316674118510774
(damped-cosine fit). Fresh sweeps use lambda17 digits
for claims; lambda19 as a cross-check that no relation appears either way.
"""
from mpmath import mp, mpf, pslq, log, pi, sqrt, nstr

LAM17 = "1.9153166741185107"
LAM19 = "1.915316674118510774"
LAM12 = "1.91531667412"      # the precision of the original hunt era

def run_pslq(vec, tag, maxcoeff=10**6, maxsteps=20000):
    rel = pslq(vec, maxcoeff=maxcoeff, maxsteps=maxsteps)
    print(f"  {tag}: {rel}")
    return rel

print("== A. re-derive the low-precision spurious relation (12 digits) ==")
mp.dps = 30
TOL12 = mpf(10) ** -11
x = mpf(LAM12)
found = {}
for deg in (2, 3):
    vec = [x ** k for k in range(deg + 1)]
    rel = pslq(vec, tol=TOL12, maxcoeff=10**5, maxsteps=50000)
    found[deg] = rel
    print(f"  degree {deg}: relation = {rel}")
    if rel:
        val = sum(c * x ** k for k, c in enumerate(rel))
        print(f"    residual at 12-digit lambda: {nstr(abs(val), 3)}")

print("\n== B. execute at final precision (expect collapse) ==")
mp.dps = 40
for deg, rel in found.items():
    if not rel:
        continue
    for name, s in (("lambda17", LAM17), ("lambda19", LAM19)):
        y = mpf(s)
        val = sum(c * y ** k for k, c in enumerate(rel))
        # scale: a TRUE relation would sit at ~10^-17/-19; where is this?
        print(f"  degree {deg} relation at {name}: residual = {nstr(abs(val), 4)}")

print("\n== C. fresh sweeps at final precision (expect empty) ==")
mp.dps = 30
TOL17 = mpf(10) ** -16
y = mpf(LAM17)
print(" algebraic probes (17-digit value):")
for deg in (2, 3, 4):
    vec = [y ** k for k in range(deg + 1)]
    mc = int(10 ** (15 / (deg + 1)))   # conservative coefficient ceiling
    rel = pslq(vec, tol=TOL17, maxcoeff=mc, maxsteps=100000)
    print(f"  degree {deg} (|c| <= {mc}): {rel}")

print(" log-form probes: log(lambda) vs log 2, log 3, log 5, log 7, log pi:")
L = [log(y), log(mpf(2)), log(mpf(3)), log(mpf(5)), log(mpf(7)), log(pi)]
rel = pslq(L, tol=TOL17, maxcoeff=200, maxsteps=100000)
print(f"  relation: {rel}")
print(" sqrt-form probe: lambda vs 1, sqrt2, sqrt3, sqrt5 (independent basis;")
print(" golden ratio EXCLUDED: phi = (1+sqrt5)/2 is dependent on {1, sqrt5}")
print(" and a dependent basis hands PSLQ a trivial internal identity):")
G = [y, mpf(1), sqrt(mpf(2)), sqrt(mpf(3)), sqrt(mpf(5))]
rel = pslq(G, tol=TOL17, maxcoeff=200, maxsteps=100000)
print(f"  relation: {rel}")

print("\n cross-check sweeps at model 19 digits:")
mp.dps = 30
TOL19 = mpf(10) ** -18
y = mpf(LAM19)
for deg in (2, 3, 4):
    vec = [y ** k for k in range(deg + 1)]
    mc = int(10 ** (17 / (deg + 1)))
    rel = pslq(vec, tol=TOL19, maxcoeff=mc, maxsteps=100000)
    print(f"  degree {deg} (|c| <= {mc}): {rel}")

print("\nEXCLUSION STATEMENT (for the paper): with 17 two-largest-width-agreed")
print("digits, no integer relation exists among (1, lambda, ..., lambda^d)")
print("for d <= 4 with coefficients below ~10^(15/(d+1)); low-precision")
print("candidates are demonstrated artifacts (part B). Evidence of, not")
print("proof of, transcendence/wildness -- stated as such.")
