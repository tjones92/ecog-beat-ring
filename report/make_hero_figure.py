"""Hero figure for Project 2 (Bellier ECoG beat-ring tests). Presentation layer only: redraws
already-computed outputs; the only computation is a held-out PCA projection of the saved Phase 2
block-average loops, for display.

Panel A  phase1/sweep_summary.csv, sweep_*.csv, nonlinear_*.csv, extcheck_*.csv
Panel B  phase2/loops_*.npz, phase2/phase2_results.csv
Panel C  phase3/validate_*.csv, phase3/phase3_results.csv, phase1/FROZEN.md + phase3/FROZEN.md (limits)

python report/make_hero_figure.py
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
P1, P2, P3 = ROOT / "phase1", ROOT / "phase2", ROOT / "phase3"
OUT = Path(__file__).resolve().parent

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, MUTED, GRID, TINT = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df", "#f2f1ed"
plt.rcParams.update({
    "font.family": ["Arial", "DejaVu Sans"], "font.size": 8.5, "axes.titlesize": 9.5, "axes.labelsize": 8.5,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK2, "axes.linewidth": 0.6, "xtick.color": INK2,
    "ytick.color": INK2, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "axes.spines.top": False,
    "axes.spines.right": False, "legend.fontsize": 7.2, "legend.frameon": False,
    "savefig.facecolor": "white", "figure.facecolor": "white", "pdf.fonttype": 42})


def grid_y(ax):
    ax.yaxis.grid(True, color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)


def panel_letter(ax, letter, title):
    ax.set_title(title, loc="left", color=INK, fontweight="bold", pad=6)
    ax.text(-0.16, 1.07, letter, transform=ax.transAxes, fontsize=13, fontweight="bold", color=INK, va="bottom")


def sub_title(ax, t):
    ax.set_title(t, loc="left", color=INK2, pad=6)


fig = plt.figure(figsize=(12.2, 7.2))
gs = GridSpec(2, 3, figure=fig, hspace=0.55, wspace=0.34, left=0.075, right=0.985, top=0.92, bottom=0.08)

# ---------------------------------------------------------------- A top: clock-ring sensitivity
ax = fig.add_subplot(gs[0, 0])
s = pd.read_csv(P1 / "sweep_summary.csv")
for reg, ls in (("SMC", "-"), ("IFG", "--")):
    for an, col in (("main", MUTED), ("trf600", BLUE)):
        g = s[(s.region == reg) & (s.analysis == an) & (s.kind == "clock_ring")].sort_values("amp")
        ax.plot(g.amp, 100 * g.ring, ls, color=col, marker="o", ms=3.5, lw=1.8,
                label=f"{reg}, {'raw signal' if an == 'main' else 'after sound model (TRF600)'}")
ax.axhline(80, color=MUTED, lw=0.8, ls=":")
ax.text(0.011, 82, "80%", color=MUTED, fontsize=7.5)
ax.set(xlabel="Simulated clock, trajectory RMS (channel SD)", ylabel="Detection rate (%)", ylim=(-3, 103), xlim=(0, 0.105))
grid_y(ax)
ax.legend(loc="lower right")
ax.text(0.003, 60, "background only: 0/300\n(all regions)", color=INK2, fontsize=7.2)
panel_letter(ax, "A", "Blind sensitivity on simulated clocks")

# ---------------------------------------------------------------- A bottom: clock vs sound
ax = fig.add_subplot(gs[1, 0])
sw = pd.concat([pd.read_csv(P1 / f"sweep_{r}.csv") for r in ("SMC", "IFG", "STG")])
nl = pd.concat([pd.read_csv(P1 / f"nonlinear_{r}.csv") for r in ("SMC", "IFG")])
ex = pd.concat([pd.read_csv(P1 / f"extcheck_{r}.csv") for r in ("SMC", "IFG")])


def rate(d):
    return 100 * (d.outcome == "ring").mean(), f"{int((d.outcome == 'ring').sum())}/{len(d)}"


rows = [
    ("Sound wave, raw signal", rate(sw[(sw.kind == "acoustic") & (sw.amp >= 0.1) & (sw.analysis == "main") & (sw.region != "STG")]), MUTED),
    ("Sound wave, TRF600", rate(sw[(sw.kind == "acoustic") & (sw.analysis == "trf600") & (sw.region != "STG")]), BLUE),
    ("Nonlinear sound, TRF600", rate(pd.concat([nl[nl.analysis == "trf600"], ex[(ex.analysis == "trf600") & ex.kind.isin(["adapt", "spectral", "saturate"])]])), BLUE),
    ("Clock under sound, TRF600", rate(sw[(sw.kind == "mix_ac0.1_ring") & (sw.analysis == "trf600") & (sw.region != "STG")]), ORANGE),
    ("Clock, adapting sound", rate(ex[(ex.kind == "mix_adapt0.2_ring0.075") & (ex.analysis == "trf600")]), ORANGE),
]
y = np.arange(len(rows))[::-1]
for yi, (lab, (r, txt), col) in zip(y, rows):
    ax.barh(yi, r, color=col, height=0.42)
    ax.text(r + 1.5, yi, txt, va="center", fontsize=7.4, color=INK2)
    ax.text(0.5, yi + 0.27, lab, va="bottom", fontsize=7.4, color=INK)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set(xlim=(0, 115), xlabel="Rotational detection rate (%)")
ax.xaxis.grid(True, color=GRID, lw=0.6)
ax.set_axisbelow(True)
sub_title(ax, "Sound removed, clock kept (SMC + IFG)")

# ---------------------------------------------------------------- B top: held-out loops
ax = fig.add_subplot(gs[0, 1])


def heldout_loop(region, an):
    z = np.load(P2 / f"loops_{region}_{an}.npz")
    TA = z["TA"].astype(float)
    TA = TA - TA.mean(1, keepdims=True)
    h = np.arange(TA.shape[0]) % 2
    V = np.linalg.svd(TA[h == 0].mean(0), full_matrices=False)[2][:2].T
    Y = TA[h == 1].mean(0) @ V / np.sqrt(TA.shape[2])
    Ytr = TA[h == 0].mean(0) @ V
    if np.sum(Ytr[:, 0] * np.roll(Ytr[:, 1], -1) - Ytr[:, 1] * np.roll(Ytr[:, 0], -1)) < 0:
        Y[:, 1] *= -1
    return np.vstack([Y, Y[:1]])


for (reg, an, col, lab) in (("STG", "main", ORANGE, "STG, raw (positive control)"),
                            ("STG", "trf600", "#f2b59c", "STG after sound model"),
                            ("SMC", "trf600", BLUE, "SMC after sound model"),
                            ("IFG", "trf600", AQUA, "IFG after sound model")):
    L = heldout_loop(reg, an)
    ax.plot(L[:, 0], L[:, 1], color=col, lw=1.8, label=lab)
    ax.plot(L[0, 0], L[0, 1], "o", color=col, ms=4)
ax.axhline(0, color=GRID, lw=0.6)
ax.axvline(0, color=GRID, lw=0.6)
ax.set_aspect("equal", adjustable="datalim")
ax.set(xlabel="Held-out PC1 (per-channel SD)", ylabel="Held-out PC2 (per-channel SD)")
ax.legend(loc="lower left", fontsize=6.6)
ax.text(0.98, 0.98, "plane fit on odd blocks,\ntrajectory from even blocks;\ndot = beat onset", transform=ax.transAxes,
        ha="right", va="top", fontsize=6.8, color=INK2)
panel_letter(ax, "B", "Real data: the only rotation is acoustic")

# ---------------------------------------------------------------- B bottom: p-values
ax = fig.add_subplot(gs[1, 1])
r2 = pd.read_csv(P2 / "phase2_results.csv")
r2 = r2[r2.scope == "population"]
xs, labs = [], []
i = 0
for reg in ("STG", "SMC", "IFG"):
    for an in ("main", "trf600", "trfx"):
        q = r2[(r2.region == reg) & (r2.analysis == an)].iloc[0]
        pa = max(q.p_area_0, q.p_area_1)
        pd_ = max(q.p_dec_off_0, q.p_dec_off_1)
        ax.plot(i - 0.12, pa, "o", color=ORANGE, ms=5, label="area (direction)" if i == 0 else None)
        ax.plot(i + 0.12, pd_, "s", color=BLUE, ms=4.5, label="decoding vs offset null" if i == 0 else None)
        labs.append(f"{reg}\n{ {'main': 'raw', 'trf600': 'TRF600', 'trfx': 'trfx'}[an] }")
        i += 1
ax.set_yscale("log")
ax.axhspan(0.0003, 0.05, color=TINT, zorder=0)
ax.axhline(0.05, color=MUTED, ls=":", lw=0.8)
ax.text(8.4, 0.0012, "pass zone: p ≤ 0.05 in both halves", ha="right", fontsize=7, color=INK2)
ax.set(ylim=(0.0003, 1.3), ylabel="p, worse of the two halves")
ax.set_xticks(range(i), labs, fontsize=6.8)
for xv in (2.5, 5.5):
    ax.axvline(xv, color=GRID, lw=0.8)
ax.legend(loc="center left", bbox_to_anchor=(0.0, 0.42), fontsize=6.9)
sub_title(ax, "Phase 2 (locked): only raw STG passes")

# ---------------------------------------------------------------- C top: limits per test
ax = fig.add_subplot(gs[0, 2])
tests = ["Beat level\n(Phase 2)", "Half-bar\nlevel", "Bar level", "Grid-free\n(drifting pulse)"]
lim = {"SMC": [0.048, 0.06, 0.07, 0.15], "IFG": [0.068, 0.075, 0.09, 0.29]}
x = np.arange(len(tests))
for k, (reg, col) in enumerate((("SMC", BLUE), ("IFG", AQUA))):
    b = ax.bar(x + (k - 0.5) * 0.36, lim[reg], width=0.34, color=col, label=reg)
ax.errorbar(x[3] - 0.18, 0.15, yerr=[[0.05], [0.05]], color=INK, lw=0.8, capsize=2)
for xi in x:
    ax.text(xi, 0.322, "none", ha="center", fontsize=7.4, color=INK2, fontweight="bold")
ax.set_xticks(x, tests, fontsize=7.2)
ax.set(ylabel="80% detection amplitude (channel SD)", ylim=(0, 0.34))
grid_y(ax)
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.86))
ax.text(1.5, 0.30, "real-data outcome in SMC and IFG", ha="center", fontsize=7, color=INK2)
panel_letter(ax, "C", "What the nulls rule out")

# ---------------------------------------------------------------- C bottom: drifting pulse
ax = fig.add_subplot(gs[1, 2])
v = pd.concat([pd.read_csv(P3 / f"validate_{r}.csv") for r in ("SMC", "IFG")])
for reg, ls in (("SMC", "-"), ("IFG", "--")):
    for t, col, lab in (("C", ORANGE, "grid-free test C"), ("grid", MUTED, "frozen beat-grid test")):
        g = v[(v.region == reg) & (v.kind == "drift") & (v.test == t)]
        g = g.groupby("amp").outcome.apply(lambda o: 100 * (o == "ring").mean())
        ax.plot(g.index, g.values, ls, color=col, marker="o", ms=3.5, lw=1.8, label=f"{reg}, {lab}")
ax.axhline(80, color=MUTED, lw=0.8, ls=":")
ax.set(xlabel="Simulated drifting pulse (channel SD)", ylabel="Detection rate (%)", ylim=(-3, 103))
grid_y(ax)
ax.legend(loc="upper left", fontsize=6.8)
sub_title(ax, "A pulse that drifts against the song")

fig.savefig(OUT / "hero_summary.png", dpi=200)
fig.savefig(OUT / "hero_summary.pdf")
print("wrote", OUT / "hero_summary.png")
