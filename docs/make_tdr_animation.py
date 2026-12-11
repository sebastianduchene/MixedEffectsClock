#!/usr/bin/env python3
"""Animated explainer for the time-dependent rate effect, for the README.

Companion to make_model_animation.py, same palette and layout. Draws a dated tree
beside the rate-against-age relationship, then loops through the two things the
model does:

    1. beta_t sweeps 0 -> -0.621. The line on the right PIVOTS about t_ref,
       which is what centring the covariate buys: clock.rate keeps meaning the
       rate of a branch of age t_ref however steep the decay gets. Deep branches
       slow down, recent ones speed up, and the tree recolours.

    2. the TDRmix threshold sweeps 0 -> 400 yr -> 0 at beta_t = -0.621. The
       young end of the curve lifts into a plateau: no decay applies below the
       threshold, so recent branches stop getting faster.

        log r_i = beta_0 + sum_k X_ik beta_k + beta_t * log(t_i / t_ref) + eps_i

Two honest details the picture is built to carry rather than hide:

  - The dots are each branch's ACTUAL rate, computed from its own child and
    parent heights through the branch-length average of max(age, threshold).
    The solid curve is the same model for a vanishingly short branch. Near the
    threshold the dots therefore sit slightly off the curve, because a branch
    that STRADDLES the threshold is part-decayed and part-flat. That gap is
    exactly the difference between the real model and flooring the midpoint,
    which is the trap the README warns about.
  - eps_i is switched off here (every branch at its expectation) so the time
    effect is visible on its own. The sibling animation is where the wobble is.

Regenerate:  python3 docs/make_tdr_animation.py
Writes:      docs/time_dependent_rates.gif
No data or BEAST needed.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.animation import FuncAnimation, PillowWriter

OUT = os.path.join(os.path.dirname(__file__), "time_dependent_rates.gif")

# ---- palette: identical to make_model_animation.py ---------------------------
COL = {"bg": "#8c98a7", "A": "#dd5430", "B": "#3b7cc9", "C": "#2f9c6a"}
FG, MUT, PANEL, LINE = "#1a2330", "#586675", "#ffffff", "#d6dde4"
EPS = "#6f52c4"
TIME = "#0f8a8a"          # the time term, kept distinct from every clade hue

# slow (deep, blue) -> background (grey) -> fast (recent, orange)
# Neutral only at the very middle: an earlier version put three greyish stops in
# the centre and nearly every branch came out the same steel colour.
RAMP = LinearSegmentedColormap.from_list(
    "tdr", ["#24558f", COL["B"], "#b9c2cc", "#e3864f", COL["A"]])

CLOCK_RATE = 1.0e-5       # the rate at t_ref
T_REF = 2000.0            # years; clock.rate is the rate of a branch this old
BETA_FINAL = -0.621       # Lemey et al.'s informative-prior mean
THR_MAX = 400.0           # how far the threshold sweep goes, in years

# ---- a dated tree ------------------------------------------------------------
# Coalescent-ish heights so that branch ages span three orders of magnitude, which
# is what makes a power law on age worth having in the first place.
rng = np.random.default_rng(11)
NTIP = 18

def coalescent_tree(ntip, scale):
    """Nodes as dicts with height; returns (root, nodes). Tips at height 0."""
    nodes = [{"h": 0.0, "kids": None, "id": i} for i in range(ntip)]
    active = list(nodes)
    h = 0.0
    nid = ntip
    while len(active) > 1:
        k = len(active)
        h += rng.exponential(scale * 2.0 / (k * (k - 1)))
        i, j = rng.choice(len(active), 2, replace=False)
        a, b = active[i], active[j]
        p = {"h": h, "kids": [a, b], "id": nid}
        nid += 1
        nodes.append(p)
        active = [x for m, x in enumerate(active) if m not in (i, j)] + [p]
    return active[0], nodes

root, nodes = coalescent_tree(NTIP, 9000.0)
# Rescale so the root sits at exactly 30 kyr. A coalescent puts most branching
# near the present, so this spans three orders of magnitude in branch age --
# which is the whole reason a power law on age is worth having.
ROOT_H = 30000.0
_scale = ROOT_H / root["h"]
for n in nodes:
    n["h"] *= _scale

# layout: y by tip order, x by height
_y = [0]
def place(n):
    if n["kids"] is None:
        n["y"] = _y[0] + 0.5
        _y[0] += 1
    else:
        for c in n["kids"]:
            place(c)
        n["y"] = sum(c["y"] for c in n["kids"]) / len(n["kids"])
place(root)

edges = []
def collect(n, parent):
    if parent is not None:
        edges.append({"c": n["h"], "p": parent["h"], "node": n, "parent": parent})
    if n["kids"] is not None:
        for c in n["kids"]:
            collect(c, n)
collect(root, None)
NE = len(edges)
MIDPOINTS = np.array([0.5 * (e["c"] + e["p"]) for e in edges])


def effective_age(child, parent, b):
    """Branch-length average of max(age, b): BEAST X's ConstrainedMidPoint.

    This is the model's actual covariate, and the reason the dots do not sit
    exactly on the point-age curve near the threshold.
    """
    if b <= 0.0:
        return 0.5 * (child + parent)
    if parent <= b:
        return b
    if child >= b:
        return 0.5 * (child + parent)
    return (0.5 * parent * parent + 0.5 * b * b - b * child) / (parent - child)


def rate_of(e, beta, b):
    a = effective_age(e["c"], e["p"], b)
    a = max(a, 1e-9)
    return CLOCK_RATE * (a / T_REF) ** beta


# ---- rate / age axes ---------------------------------------------------------
AGE_LO, AGE_HI = 8.0, ROOT_H * 1.25
RATE_LO = CLOCK_RATE * (AGE_HI / T_REF) ** BETA_FINAL * 0.72
RATE_HI = CLOCK_RATE * (AGE_LO / T_REF) ** BETA_FINAL * 1.35
lRATE_LO, lRATE_HI = np.log(RATE_LO), np.log(RATE_HI)
NORM = Normalize(lRATE_LO, lRATE_HI)

def width_of(r):
    t = float(np.clip(NORM(np.log(r)), 0, 1))
    return 1.8 + t * (7.6 - 1.8)

# ---- figure ------------------------------------------------------------------
plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
fig = plt.figure(figsize=(9.2, 4.9), dpi=112)
fig.patch.set_facecolor(PANEL)
gs = fig.add_gridspec(1, 2, width_ratios=[0.95, 1.05], left=0.025, right=0.985,
                      top=0.755, bottom=0.115, wspace=0.11)
axT = fig.add_subplot(gs[0]); axR = fig.add_subplot(gs[1])
for ax in (axT, axR):
    ax.set_facecolor(PANEL)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks([]); ax.set_yticks([])

fig.text(0.025, 0.962, "Time-dependent rates: older branches run slower",
         ha="left", va="center", fontsize=13, color=FG, weight="bold")

def colored_eq(x, y, frags, fs):
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    for s, c, w in frags:
        t = fig.text(x, y, s, color=c, fontsize=fs, ha="left", va="center", weight=w)
        bb = t.get_window_extent(renderer=rend)
        x += inv.transform((bb.width, 0))[0] - inv.transform((0, 0))[0]

colored_eq(0.025, 0.903, [
    (r"$\log r_i = $", FG, "normal"),
    (r"$\beta_0$", COL["bg"], "bold"),
    (r"$\, + \,$", MUT, "normal"),
    (r"$\sum_k X_{ik}\,\beta_k$", COL["A"], "bold"),
    (r"$\, + \,$", MUT, "normal"),
    (r"$\beta_t \log(t_i / t_{\mathrm{ref}})$", TIME, "bold"),
    (r"$\, + \,$", MUT, "normal"),
    (r"$\varepsilon_i$", EPS, "bold"),
], 11.5)

axT.set_title("branches coloured by their rate", fontsize=10, color=MUT, pad=5)
axR.set_title("rate against branch age", fontsize=10, color=MUT, pad=5)

# --- tree panel ---------------------------------------------------------------
def TX(h):
    return 0.955 - (h / ROOT_H) * 0.90          # age increases to the LEFT
def TY(y):
    return 0.95 - (y / NTIP) * 0.90

for n in nodes:
    if n["kids"] is not None:
        ys = [TY(c["y"]) for c in n["kids"]]
        axT.plot([TX(n["h"])] * 2, [min(ys), max(ys)], color=LINE, lw=1.0, zorder=1)
axT.plot([TX(ROOT_H) - 0.035, TX(ROOT_H)], [TY(root["y"])] * 2,
         color=LINE, lw=1.0, zorder=1)

branch_lines = []
for e in edges:
    y = TY(e["node"]["y"])
    (ln,) = axT.plot([TX(e["p"]), TX(e["c"])], [y, y], color=COL["bg"], lw=2,
                     solid_capstyle="round", zorder=2)
    branch_lines.append(ln)

# a time axis under the tree, so "age" is a real quantity not a direction
axT.plot([TX(ROOT_H), TX(0.0)], [0.045, 0.045], color=LINE, lw=1.0, zorder=1)
for age in (0, 10000, 20000, 30000):
    if age <= ROOT_H:
        axT.plot([TX(age)] * 2, [0.032, 0.045], color=LINE, lw=1.0, zorder=1)
        axT.text(TX(age), 0.005, "present" if age == 0 else f"{age//1000}k",
                 ha="center", va="center", fontsize=8, color=MUT)
tref_line_T = axT.axvline(TX(T_REF), color=TIME, lw=1.0, ls=(0, (2, 3)),
                          alpha=0.75, zorder=1)
axT.text(TX(T_REF), 0.985, r"$t_{\mathrm{ref}}$", ha="center", va="center",
         fontsize=8.5, color=TIME)
axT.set_xlim(0, 1); axT.set_ylim(0, 1)

# --- rate-vs-age panel --------------------------------------------------------
def RX(age):
    """Age to panel x. REVERSED: age increases to the LEFT, as in the tree.

    The two panels sit side by side and the eye reads across them, so they must
    agree on which way time runs. They cannot agree on scale -- a dated tree is
    linear in time and this panel is logarithmic in age -- but direction is the
    part that misleads if it disagrees.
    """
    la = np.log(max(age, AGE_LO))
    return 0.975 - (la - np.log(AGE_LO)) / (np.log(AGE_HI) - np.log(AGE_LO)) * 0.86
def RY(rate):
    return 0.14 + float(np.clip(NORM(np.log(rate)), 0, 1)) * 0.76

for age in (10, 100, 1000, 10000):
    x = RX(age)
    axR.plot([x, x], [0.11, 0.93], color=LINE, lw=0.8, ls=(0, (2, 3)), zorder=1)
    lab = {10: "10 yr", 100: "100 yr", 1000: "1 kyr", 10000: "10 kyr"}[age]
    axR.text(x, 0.065, lab, ha="center", va="center", fontsize=8, color=MUT)
axR.text(0.55, 0.012, "branch midpoint age  (log scale, older to the left as in the tree)",
         ha="center", va="center", fontsize=8.5, color=MUT)
axR.text(0.013, 0.52, "branch rate", ha="center", va="center", fontsize=8.5,
         color=MUT, rotation=90)
# a real scale, so "rate" is a quantity and the ~30-fold span is legible
for r, lab in ((3e-6, "3e-6"), (1e-5, "1e-5"), (3e-5, "3e-5"), (1e-4, "1e-4")):
    if lRATE_LO <= np.log(r) <= lRATE_HI:
        y = RY(r)
        axR.plot([0.090, 0.105], [y, y], color=LINE, lw=1.0, zorder=1)
        axR.text(0.087, y, lab, ha="right", va="center", fontsize=7.5, color=MUT)

# the pivot: clock.rate at t_ref, fixed however beta_t moves
axR.plot([RX(T_REF)] * 2, [0.11, 0.93], color=TIME, lw=1.1, ls=(0, (2, 3)),
         alpha=0.8, zorder=2)
axR.text(RX(T_REF), 0.965, r"$t_{\mathrm{ref}}$", ha="center", va="center",
         fontsize=8.5, color=TIME)
axR.plot([RX(T_REF)], [RY(CLOCK_RATE)], "o", ms=7, mfc=PANEL, mec=TIME,
         mew=1.6, zorder=6)
axR.text(RX(T_REF) - 0.018, RY(CLOCK_RATE) + 0.058, "clock.rate", ha="right",
         va="center", fontsize=8.5, color=TIME)

AGE_GRID = np.exp(np.linspace(np.log(AGE_LO), np.log(AGE_HI), 220))
(curve,) = axR.plot([], [], color=TIME, lw=2.0, zorder=4, solid_capstyle="round")
(flat_ref,) = axR.plot([], [], color=MUT, lw=1.0, ls=(0, (4, 3)), alpha=0.55, zorder=3)
dots = axR.scatter(np.zeros(NE), np.zeros(NE), s=30, c=np.zeros(NE), cmap=RAMP,
                   norm=NORM, edgecolor=PANEL, linewidth=0.6, zorder=5)
# axvspan returns a Rectangle here (a Polygon in newer matplotlib), so the band is
# moved with set_x/set_width rather than set_xy.
thr_band = axR.axvspan(RX(AGE_LO), RX(AGE_LO), color=TIME, alpha=0.085,
                       lw=0, zorder=1)

def set_band(xa, xb):
    x0, x1 = (xa, xb) if xa <= xb else (xb, xa)
    thr_band.set_x(x0)
    thr_band.set_width(max(x1 - x0, 0.0))
thr_label = axR.text(0, 0.885, "", ha="center", va="center", fontsize=8.5,
                     color=TIME)
axR.set_xlim(0, 1); axR.set_ylim(0, 1)

caption = fig.text(0.025, 0.845, "", ha="left", va="center", fontsize=9.5,
                   color=MUT)

# ---- the loop ----------------------------------------------------------------
# A: beta_t 0 -> -0.621.  B: threshold 0 -> 400 -> 0.  C: beta_t back to 0.
FA, FB, FC = 22, 40, 22
FRAMES = FA + FB + FC

def smooth(f):
    return f * f * (3 - 2 * f)

def state(frame):
    if frame < FA:
        f = smooth(frame / FA)
        return BETA_FINAL * f, 0.0, "A"
    if frame < FA + FB:
        f = (frame - FA) / FB
        tri = 1 - abs(2 * f - 1)              # 0 -> 1 -> 0
        return BETA_FINAL, THR_MAX * smooth(tri), "B"
    f = smooth((frame - FA - FB) / FC)
    return BETA_FINAL * (1 - f), 0.0, "C"

SUB_A = (r"$\beta_t$ steepens: the line pivots about $t_{\mathrm{ref}}$, "
         r"so clock.rate keeps its meaning")
SUB_B = "the TDRmix threshold rises: below it, no decay applies"

def update(frame):
    beta, thr, seg = state(frame)

    rates = np.array([rate_of(e, beta, thr) for e in edges])
    for ln, r in zip(branch_lines, rates):
        ln.set_linewidth(width_of(r))
        ln.set_color(RAMP(NORM(np.log(r))))

    ys = np.array([RY(r) for r in rates])
    xs = np.array([RX(m) for m in MIDPOINTS])
    dots.set_offsets(np.column_stack([xs, ys]))
    dots.set_array(np.log(rates))

    # the model for a vanishingly short branch: a straight line, bent flat below
    # the threshold. The dots depart from it exactly where a branch straddles it.
    cy = [RY(CLOCK_RATE * (max(a, thr) / T_REF) ** beta) for a in AGE_GRID]
    curve.set_data([RX(a) for a in AGE_GRID], cy)

    if thr > 1.0:
        fy = [RY(CLOCK_RATE * (a / T_REF) ** beta) for a in AGE_GRID]
        flat_ref.set_data([RX(a) for a in AGE_GRID], fy)
        set_band(RX(AGE_LO), RX(thr))
        thr_label.set_position(((RX(AGE_LO) + RX(thr)) / 2, 0.885))
        thr_label.set_text(f"threshold\n{thr:.0f} yr" if thr > 60 else "")
    else:
        flat_ref.set_data([], [])
        set_band(RX(AGE_LO), RX(AGE_LO))
        thr_label.set_text("")

    if seg == "B":
        caption.set_text(SUB_B)
    else:
        caption.set_text(SUB_A)
    caption.set_color(TIME if seg == "B" else MUT)
    return branch_lines + [curve, flat_ref, dots, thr_band, thr_label, caption]


anim = FuncAnimation(fig, update, frames=FRAMES, interval=60, blit=False)
anim.save(OUT, writer=PillowWriter(fps=17))
print(f"wrote {OUT}  ({FRAMES} frames, {os.path.getsize(OUT)/1024:.0f} KB)")
