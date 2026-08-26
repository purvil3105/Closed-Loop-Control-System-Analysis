"""
Renders the result figures for the "Closed-Loop Control System Analysis" project.

These plots reproduce EXACTLY what the MATLAB scripts (main.m + functions/) compute:
they use the same transfer functions and the same numeric results. This helper only
exists so the repository ships with figures for users who do not have MATLAB installed
(the .m files regenerate identical plots via saveas()).

Plant:  G(s) = 1 / ( s (s+1) (s+2) )        (Type-1, third order, no zeros)
Design: proportional gain K for dominant damping ratio zeta = 0.5
"""
import numpy as np
from scipy import signal
import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams.update({
    "figure.dpi": 120, "savefig.dpi": 120, "font.size": 11,
    "axes.grid": True, "grid.alpha": 0.35, "axes.axisbelow": True,
    "figure.facecolor": "white", "savefig.bbox": "tight",
})
BLUE, RED, GREEN, ORANGE, PURPLE = "#0072BD", "#D95319", "#2E8B57", "#EDB120", "#7E2F8E"

# ----------------------------------------------------------------------------
# System definition & key results (mirrors system_model.m / main.m)
# ----------------------------------------------------------------------------
num_G = [1.0]
den_G = [1, 3, 2, 0]                 # s^3 + 3s^2 + 2s
G = signal.TransferFunction(num_G, den_G)
ol_poles = np.roots(den_G)

zeta = 0.5
wn = 2/3
p3 = 3 - wn
K = wn**2 * p3                       # = 1.0370  design gain
den_cl = [1, 3, 2, K]
cl_poles = np.roots(den_cl)
Tcl = signal.TransferFunction([K], den_cl)

Kc = 6.0                             # critical gain (Routh)
w_cross = np.sqrt(2)                 # jw-axis crossing frequency
# breakaway point: 3s^2 + 6s + 2 = 0  ->  s = -1 + 1/sqrt(3)
s_break = -1 + 1/np.sqrt(3)
K_break = -(s_break**3 + 3*s_break**2 + 2*s_break)

print("design K       = %.4f" % K)
print("closed poles   = %s" % np.round(cl_poles, 4))
print("breakaway s    = %.4f  (K=%.4f)" % (s_break, K_break))

# ----------------------------------------------------------------------------
# Fig 1 - Open-loop pole-zero map
# ----------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(6, 5))
ax.axhline(0, color="k", lw=0.8); ax.axvline(0, color="k", lw=0.8)
ax.plot(ol_poles.real, ol_poles.imag, "x", color=BLUE, ms=13, mew=2.5, label="open-loop poles")
for pp in ol_poles:
    ax.annotate(f"s={pp.real:.0f}", (pp.real, pp.imag), textcoords="offset points",
                xytext=(6, 8), fontsize=10)
ax.set(xlim=(-2.6, 0.6), ylim=(-1, 1), xlabel="Real Axis (1/s)", ylabel="Imag Axis (1/s)",
       title="Open-Loop Pole–Zero Map:  G(s)=1/[s(s+1)(s+2)]")
ax.legend(loc="upper left")
fig.savefig("01_open_loop_pzmap.png"); plt.close(fig)

# ----------------------------------------------------------------------------
# Fig 2 - Open-loop step response (diverges: integrator -> motivates feedback)
# ----------------------------------------------------------------------------
t = np.linspace(0, 10, 2000)
_, y_ol = signal.step(G, T=t)
fig, ax = plt.subplots(figsize=(6.5, 4.5))
ax.plot(t, y_ol, color=RED, lw=2)
ax.set(xlabel="Time (s)", ylabel="Output c(t)",
       title="Open-Loop Step Response — unbounded (pole at origin)")
ax.text(0.03, 0.92, "Output grows without bound\n→ open loop cannot track a set-point\n→ feedback is required",
        transform=ax.transAxes, va="top", fontsize=10,
        bbox=dict(boxstyle="round", fc="#fff3e0", ec=RED, alpha=0.9))
fig.savefig("02_open_loop_step.png"); plt.close(fig)

# ----------------------------------------------------------------------------
# Fig 3 - Root locus (the centerpiece)
# ----------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7, 6.2))
ax.axhline(0, color="k", lw=0.8); ax.axvline(0, color="k", lw=0.8)

Kvals = np.concatenate([np.linspace(0, 6, 4000), np.linspace(6, 200, 4000)])
locus = np.array([np.roots([1, 3, 2, kk]) for kk in Kvals])
# order the three branches for continuous coloured curves
locus_sorted = np.copy(locus)
for i in range(1, len(Kvals)):
    prev = locus_sorted[i-1]; cur = locus[i]; used = [False]*3; order = [0, 0, 0]
    for a in range(3):
        d = [abs(cur[b]-prev[a]) if not used[b] else 1e9 for b in range(3)]
        b = int(np.argmin(d)); order[a] = cur[b]; used[b] = True
    locus_sorted[i] = order
for b in range(3):
    ax.plot(locus_sorted[:, b].real, locus_sorted[:, b].imag, color=BLUE, lw=1.3)

# asymptotes: centroid -1, angles +-60, 180
centroid = -1.0
for ang in (60, 180, -60):
    L = 3.2
    ax.plot([centroid, centroid + L*np.cos(np.radians(ang))],
            [0, L*np.sin(np.radians(ang))], "--", color="0.6", lw=1)
# zeta = 0.5 damping ray
r = 3.0
ax.plot([0, -r*zeta], [0, r*np.sqrt(1-zeta**2)], ":", color=GREEN, lw=1.6)
ax.plot([0, -r*zeta], [0, -r*np.sqrt(1-zeta**2)], ":", color=GREEN, lw=1.6)
ax.text(-1.15, 1.75, "ζ = 0.5 line", color=GREEN, fontsize=10, rotation=60)

ax.plot(ol_poles.real, ol_poles.imag, "x", color=BLUE, ms=12, mew=2.5, label="open-loop poles")
ax.plot([s_break], [0], "o", color=PURPLE, ms=8, label=f"breakaway (K={K_break:.3f})")
ax.plot([0, 0], [w_cross, -w_cross], "s", color=RED, ms=8, label=f"jω crossing (K=6, ω=√2)")
dom = cl_poles[np.argmax(cl_poles.real)]
ax.plot([dom.real, dom.real], [dom.imag, -dom.imag], "*", color="k", ms=15,
        label=f"design point (K={K:.3f})")

ax.set(xlim=(-3.4, 0.7), ylim=(-2.6, 2.6), xlabel="Real Axis (1/s)", ylabel="Imag Axis (1/s)",
       title="Root Locus of  K·G(s),  G(s)=1/[s(s+1)(s+2)]")
ax.legend(loc="lower left", fontsize=8.5)
ax.set_aspect("equal", adjustable="box")
fig.savefig("03_root_locus.png"); plt.close(fig)

# ----------------------------------------------------------------------------
# Fig 4 - Designed closed-loop step response with performance annotations
# ----------------------------------------------------------------------------
t = np.linspace(0, 25, 20000)
_, y = signal.step(Tcl, T=t)
yf = y[-1]
OS = (y.max()-yf)/yf*100
tp = t[np.argmax(y)]
outside = np.where(np.abs(y-yf) > 0.02*yf)[0]
ts = t[outside[-1]]
fig, ax = plt.subplots(figsize=(7, 4.8))
ax.plot(t, y, color=BLUE, lw=2, label=f"closed loop, K={K:.3f}")
ax.axhline(yf, color="0.5", lw=1, ls="--")
ax.axhline(yf*1.02, color="0.8", lw=0.8); ax.axhline(yf*0.98, color="0.8", lw=0.8)
ax.plot(tp, y.max(), "o", color=RED, ms=7)
ax.annotate(f"peak {y.max():.3f}\n%OS = {OS:.1f}%", (tp, y.max()),
            textcoords="offset points", xytext=(12, -4), color=RED, fontsize=10)
ax.plot(ts, y[outside[-1]], "s", color=GREEN, ms=7)
ax.annotate(f"Ts(2%) ≈ {ts:.1f}s", (ts, yf), textcoords="offset points",
            xytext=(-30, 20), color=GREEN, fontsize=10)
ax.set(xlabel="Time (s)", ylabel="Output c(t)", ylim=(0, 1.3),
       title="Closed-Loop Step Response (proportional design, ζ≈0.5)")
ax.legend(loc="lower right")
fig.savefig("04_closed_loop_step.png"); plt.close(fig)

# ----------------------------------------------------------------------------
# Fig 5 - Gain sweep: effect of K on the closed-loop step response
# ----------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7, 4.8))
t = np.linspace(0, 30, 20000)
cases = [(K_break, "0.385 (breakaway, critically damped)", GREEN),
         (K, f"{K:.3f} (design, ζ=0.5)", BLUE),
         (3.0, "3.0 (lightly damped)", ORANGE),
         (6.0, "6.0 (critical → sustained oscillation)", RED)]
for kk, lab, col in cases:
    _, yy = signal.step(signal.TransferFunction([kk], [1, 3, 2, kk]), T=t)
    ax.plot(t, yy, color=col, lw=1.8, label=f"K = {lab}")
ax.axhline(1, color="0.5", lw=1, ls="--")
ax.set(xlabel="Time (s)", ylabel="Output c(t)", ylim=(0, 2.1),
       title="Effect of Proportional Gain K on Closed-Loop Response")
ax.legend(loc="upper right", fontsize=9)
fig.savefig("05_gain_sweep.png"); plt.close(fig)

# ----------------------------------------------------------------------------
# Fig 6 - Closed-loop pole-zero map at design K
# ----------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(6.4, 5.2))
ax.axhline(0, color="k", lw=0.8); ax.axvline(0, color="k", lw=0.8)
r = 3.0
ax.plot([0, -r*zeta], [0, r*np.sqrt(1-zeta**2)], ":", color=GREEN, lw=1.5)
ax.plot([0, -r*zeta], [0, -r*np.sqrt(1-zeta**2)], ":", color=GREEN, lw=1.5)
ax.plot(cl_poles.real, cl_poles.imag, "x", color=RED, ms=13, mew=2.5, label="closed-loop poles")
ax.plot(ol_poles.real, ol_poles.imag, "x", color="0.7", ms=10, mew=2, label="open-loop poles")
dom = cl_poles[np.argmax(cl_poles.real)]
ax.annotate("dominant pair\n−0.333 ± j0.577\n(ζ=0.5, ωn=0.667)",
            (dom.real, abs(dom.imag)), textcoords="offset points", xytext=(10, -6),
            fontsize=9, color=RED)
ax.annotate("non-dominant\n−2.333\n(≈7× faster)", (-p3, 0), textcoords="offset points",
            xytext=(-40, 25), fontsize=9, color=RED)
ax.set(xlim=(-2.8, 0.4), ylim=(-1.4, 1.4), xlabel="Real Axis (1/s)", ylabel="Imag Axis (1/s)",
       title=f"Closed-Loop Pole–Zero Map (K={K:.3f})")
ax.legend(loc="lower left", fontsize=9)
fig.savefig("06_closed_loop_pzmap.png"); plt.close(fig)

# ----------------------------------------------------------------------------
# Fig 7 - Marginal stability at the critical gain K = 6
# ----------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7, 4.5))
t = np.linspace(0, 40, 20000)
_, yc = signal.step(signal.TransferFunction([Kc], [1, 3, 2, Kc]), T=t)
ax.plot(t, yc, color=RED, lw=1.8)
ax.axhline(1, color="0.5", lw=1, ls="--")
ax.set(xlabel="Time (s)", ylabel="Output c(t)",
       title=f"Marginal Stability at Critical Gain K = 6  (sustained oscillation, ω=√2≈1.414 rad/s)")
ax.text(0.03, 0.93, "Closed-loop poles sit on the jω axis (±j√2).\nFor K>6 they cross into the RHP → unstable.",
        transform=ax.transAxes, va="top", fontsize=9.5,
        bbox=dict(boxstyle="round", fc="#ffebee", ec=RED, alpha=0.9))
fig.savefig("07_stability_Kcritical.png"); plt.close(fig)

print("all figures rendered")
