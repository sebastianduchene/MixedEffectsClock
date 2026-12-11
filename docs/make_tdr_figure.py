#!/usr/bin/env python3
"""Static four-panel figure for docs/TIME_DEPENDENT_RATES.md.

The README's animation shows what the model does; this shows how it works, and
it survives printing. Same palette as the animations.

    A  the power law family: every curve passes through (t_ref, clock.rate),
       so centring the covariate is what keeps clock.rate interpretable.
    B  the three regimes of the threshold, as branches on a time axis.
    C  what the threshold does to the rate curve.
    D  why the threshold is NOT a floor on the midpoint: the two agree away
       from the threshold and disagree for every branch that straddles it.

Regenerate:  python3 docs/make_tdr_figure.py
Writes:      docs/tdr_model.png  (and .pdf)
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(__file__)
COL = {"bg": "#8c98a7", "A": "#dd5430", "B": "#3b7cc9", "C": "#2f9c6a"}
FG, MUT, PANEL, LINE = "#1a2330", "#586675", "#ffffff", "#d6dde4"
TIME = "#0f8a8a"

CLOCK_RATE = 1.0e-5
T_REF = 2000.0


def effective_age(child, parent, b):
    """Branch-length average of max(age, b)."""
    if b <= 0.0:
        return 0.5 * (child + parent)
    if parent <= b:
        return b
    if child >= b:
        return 0.5 * (child + parent)
    return (0.5 * parent * parent + 0.5 * b * b - b * child) / (parent - child)


plt.rcParams.update({"font.family": "DejaVu Sans"})
fig, axes = plt.subplots(2, 2, figsize=(10.0, 7.2), dpi=130)
fig.patch.set_facecolor(PANEL)
for ax in axes.ravel():
    ax.set_facecolor(PANEL)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(LINE)
    ax.tick_params(colors=MUT, labelsize=8, length=3)

# ---------------------------------------------------------------- A: power law
axA = axes[0, 0]
ages = np.logspace(np.log10(5), np.log10(50000), 300)
for beta, style in ((0.0, (0, (4, 3))), (-0.3, (0, (6, 2))), (-0.621, "-"),
                    (-0.9, (0, (1, 1.6)))):
    r = CLOCK_RATE * (ages / T_REF) ** beta
    lw = 2.4 if beta == -0.621 else 1.5
    col = TIME if beta == -0.621 else (MUT if beta == 0.0 else COL["B"])
    alpha = 1.0 if beta in (0.0, -0.621) else 0.55
    axA.plot(ages, r, ls=style, color=col, lw=lw, alpha=alpha,
             label=r"$\beta_t=%.3g$" % beta + ("  (Lemey et al.)" if beta == -0.621 else
                                               ("  no effect" if beta == 0 else "")))
axA.axvline(T_REF, color=TIME, lw=1.0, ls=(0, (2, 3)), alpha=0.8)
axA.plot([T_REF], [CLOCK_RATE], "o", ms=8, mfc=PANEL, mec=TIME, mew=1.8, zorder=5)
axA.annotate("every curve passes through\n" r"$(t_{\mathrm{ref}},\ \mathtt{clock.rate})$",
             xy=(T_REF, CLOCK_RATE), xytext=(60, 2.6e-6), fontsize=8, color=TIME,
             arrowprops=dict(arrowstyle="->", color=TIME, lw=1.0))
axA.set_xscale("log"); axA.set_yscale("log")
axA.set_xlabel("branch age  $t_i$  (yr)", fontsize=9, color=MUT)
axA.set_ylabel("branch rate  $r_i$  (subs/site/yr)", fontsize=9, color=MUT)
axA.set_title("A.  a power law, pivoting on $t_{\\mathrm{ref}}$",
              fontsize=10.5, color=FG, loc="left", weight="bold")
axA.legend(fontsize=7.5, frameon=False, labelcolor=MUT, loc="upper right")

# ------------------------------------------------------- B: the three regimes
axB = axes[0, 1]
B_THR = 400.0
axB.axvspan(0, B_THR, color=TIME, alpha=0.09, lw=0)
axB.axvline(B_THR, color=TIME, lw=1.3, ls=(0, (3, 2)))
axB.text(B_THR + 40, 3.80, "threshold $b$ = 400 yr", color=TIME, fontsize=8.5,
         ha="left", va="center")

regimes = [
    (3.0, 60, 300, "wholly younger than $b$", r"$a_i = b$", COL["C"]),
    (2.0, 150, 900, "straddles $b$", r"$a_i = \frac{p^2/2\,+\,b^2/2\,-\,bc}{p-c}$",
     COL["A"]),
    (1.0, 700, 1500, "wholly older than $b$", r"$a_i = (c+p)/2$", COL["B"]),
]
for y, c, p, label, formula, col in regimes:
    axB.plot([c, p], [y, y], color=col, lw=5, solid_capstyle="butt", zorder=3)
    axB.plot([c, p], [y, y], "|", color=col, ms=11, mew=1.6, zorder=4)
    a = effective_age(c, p, B_THR)
    axB.plot([a], [y], "o", ms=7, mfc=PANEL, mec=col, mew=1.8, zorder=5)
    axB.text(c - 30, y + 0.34, label, fontsize=8.5, color=col, ha="left", va="center")
    axB.text(1560, y + 0.07, formula, fontsize=8.5, color=MUT, ha="left", va="center")
    axB.text(a, y - 0.26, "$a_i$=%.0f" % a, fontsize=7.5, color=col,
             ha="center", va="center")
axB.text(60, 0.42, "child height $c$ and parent height $p$ marked by the bars;\n"
                   "the circle is the effective age $a_i$ the model uses",
         fontsize=7.5, color=MUT, ha="left", va="center")
axB.set_xlim(0, 2750); axB.set_ylim(0.15, 4.10)
axB.set_yticks([])
axB.set_xlabel("age before present  (yr)", fontsize=9, color=MUT)
axB.set_title("B.  the threshold: three regimes", fontsize=10.5, color=FG,
              loc="left", weight="bold")

# ------------------------------------------------- C: threshold on the curve
axC = axes[1, 0]
beta = -0.621
axC.plot(ages, CLOCK_RATE * (ages / T_REF) ** beta, ls=(0, (4, 3)), color=MUT,
         lw=1.3, label="no threshold")
for b, col, al in ((100.0, COL["B"], 0.55), (400.0, TIME, 1.0),
                   (1500.0, COL["A"], 0.75)):
    r = [CLOCK_RATE * (max(a, b) / T_REF) ** beta for a in ages]
    axC.plot(ages, r, color=col, lw=2.0, alpha=al, label="$b$ = %.0f yr" % b)
axC.set_xscale("log"); axC.set_yscale("log")
axC.set_xlabel("branch age  $t_i$  (yr)", fontsize=9, color=MUT)
axC.set_ylabel("branch rate  $r_i$  (subs/site/yr)", fontsize=9, color=MUT)
axC.set_title("C.  below $b$, no decay applies", fontsize=10.5, color=FG,
              loc="left", weight="bold")
axC.legend(fontsize=7.5, frameon=False, labelcolor=MUT, loc="upper right")

# ------------------------------------------------ D: the average is not a floor
axD = axes[1, 1]
B_THR = 400.0
LEN = 600.0                      # one branch length, slid across the threshold
mids = np.linspace(20, 1800, 400)
exact, floored = [], []
for m in mids:
    c, p = max(m - LEN / 2, 0.0), m + LEN / 2
    exact.append(effective_age(c, p, B_THR))
    floored.append(max(m, B_THR))
axD.axvspan(0, B_THR, color=TIME, alpha=0.09, lw=0)
axD.plot(mids, mids, color=MUT, lw=1.1, ls=(0, (1, 2.5)), alpha=0.7,
         label="no threshold ($a_i$ = midpoint)")
axD.plot(mids, floored, color=COL["A"], lw=2.0, ls=(0, (5, 2)),
         label="floored midpoint  (WRONG)")
axD.plot(mids, exact, color=TIME, lw=2.4, label="branch average  (the model)")
axD.fill_between(mids, floored, exact, color=COL["A"], alpha=0.30, lw=0)
axD.axvline(B_THR, color=TIME, lw=1.0, ls=(0, (3, 2)), alpha=0.8)
# No arrow: every version of one read as a third data line. The shaded wedge
# between the two curves is the pointer.
axD.text(120, 1270, "shaded: where the two disagree —\nevery branch that STRADDLES\n"
                    "the threshold",
         fontsize=8.5, color=COL["A"], ha="left", va="top")
axD.set_xlabel("branch midpoint age  (yr),  branch length 600 yr", fontsize=9, color=MUT)
axD.set_ylabel("effective age  $a_i$  (yr)", fontsize=9, color=MUT)
axD.set_title("D.  why $\\mathtt{timeThreshold}$ is not $\\mathtt{timeFloor}$",
              fontsize=10.5, color=FG, loc="left", weight="bold")
axD.legend(fontsize=7.5, frameon=False, labelcolor=MUT, loc="lower right",
           bbox_to_anchor=(1.0, 0.02))
axD.set_xlim(0, 1800); axD.set_ylim(0, 1500)

fig.tight_layout(pad=1.6, h_pad=2.4, w_pad=2.2)
for ext in ("png", "pdf"):
    out = os.path.join(HERE, "tdr_model." + ext)
    fig.savefig(out, facecolor=PANEL, dpi=130)
    print("wrote", out)
