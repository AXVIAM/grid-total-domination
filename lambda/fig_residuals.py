#!/usr/bin/env python3
"""Paper figure: signed cylinder residuals vs width with the fitted
damped cosine (window 18-26 parameters recomputed here from the
certified values, not quoted from memory). Grayscale only; sign encoded
by marker fill (filled = positive, open = negative); |residual| on a
log axis; fitted |A rho^m cos(omega m + phi)| thin line; envelope
A rho^m dotted. Output: fig_residuals.pdf for \\includegraphics."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpmath import mp, mpf, matrix, lu_solve, cos, acos, sqrt, atan2, sin, pi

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
# refit window 18-26 exactly as in lam_fit.py (linear recurrence trick)
ms = [18, 20, 22, 24, 26]
A3 = matrix(3, 3); b3 = matrix(3, 1)
for r in range(3):
    m = ms[r]
    A3[r, 0] = C2[m + 2]; A3[r, 1] = -C2[m]; A3[r, 2] = mpf(1)
    b3[r] = C2[m + 4]
p, q, u = lu_solve(A3, b3)
lam = u / (1 - p + q)
rho = q ** mpf("0.25")
w = acos(p / (2 * rho ** 2)) / 2
e22, e24 = C2[22] - lam, C2[24] - lam
M2 = matrix(2, 2)
M2[0, 0] = rho ** 22 * cos(w * 22); M2[0, 1] = rho ** 22 * sin(w * 22)
M2[1, 0] = rho ** 24 * cos(w * 24); M2[1, 1] = rho ** 24 * sin(w * 24)
X, Y = lu_solve(M2, matrix([e22, e24]))
Aamp = sqrt(X * X + Y * Y); phi = atan2(-Y, X)
print(f"refit: lam={mp.nstr(lam,21)} rho={mp.nstr(rho,6)} "
      f"period={mp.nstr(2*pi/w,4)} A={mp.nstr(Aamp,4)} phi={mp.nstr(phi,4)}")

widths = sorted(C2)
resid = [float(C2[m] - lam) for m in widths]
mg = np.linspace(7.5, 27.5, 800)
model = [float(Aamp) * float(rho) ** x * np.cos(float(w) * x + float(phi))
         for x in mg]
env = [float(Aamp) * float(rho) ** x for x in mg]

fig, ax = plt.subplots(figsize=(4.8, 3.2))
ax.plot(mg, np.abs(model), lw=0.9, color="0.2", zorder=2)
ax.plot(mg, env, lw=0.8, ls=":", color="0.45", zorder=1)
pos = [(m, r) for m, r in zip(widths, resid) if r > 0]
neg = [(m, r) for m, r in zip(widths, resid) if r < 0]
ax.scatter([m for m, r in pos], [abs(r) for m, r in pos], s=28,
           facecolors="black", edgecolors="black", zorder=3,
           label="residual $> 0$")
ax.scatter([m for m, r in neg], [abs(r) for m, r in neg], s=30,
           facecolors="white", edgecolors="black", linewidths=1.1,
           zorder=3, label="residual $< 0$")
ax.set_yscale("log")
ax.set_xlim(7, 28)
ax.set_xticks(widths)
ax.set_xlabel("width $m$")
ax.set_ylabel(r"$|\lambda_{\mathrm{per}}(m) - \lambda|$")
ax.legend(frameon=False, fontsize=8, loc="upper right")
ax.grid(True, which="major", lw=0.3, color="0.85", zorder=0)
ax.tick_params(labelsize=8)
for spine in ("top", "right"):
    ax.spines[spine].set_visible(False)
fig.tight_layout()
fig.savefig("fig_residuals.pdf")
print("saved fig_residuals.pdf")
