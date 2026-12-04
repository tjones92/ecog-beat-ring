"""Summarize the Phase 1 sweep (sweep_<REGION>.csv) -> sweep_summary.{json,csv,png}."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
d = pd.concat([pd.read_csv(HERE / f"sweep_{r}.csv") for r in ("SMC", "IFG", "STG")])
d["ring"] = d.outcome == "ring"
d["locked_any"] = d.outcome.isin(["ring", "locked"])
rate = d.groupby(["region", "analysis", "kind", "amp"]).agg(n=("ring", "size"), ring=("ring", "mean"),
                                                            locked_any=("locked_any", "mean")).reset_index()
rate.to_csv(HERE / "sweep_summary.csv", index=False)


def a80(g, col):
    g = g.sort_values("amp")
    x, y = g.amp.to_numpy(), g[col].to_numpy()
    if y.max() < 0.8:
        return None
    i = np.argmax(y >= 0.8)
    if i == 0:
        return float(x[0])
    return float(np.interp(0.8, [y[i - 1], y[i]], [x[i - 1], x[i]]))


def upper95(k, n):  # one-sided exact (Clopper-Pearson) upper bound
    from scipy.stats import beta
    return float(beta.ppf(0.95, k + 1, n - k)) if k < n else 1.0


summ = {}
for (reg, an), g in rate.groupby(["region", "analysis"]):
    s = {}
    none = d[(d.region == reg) & (d.analysis == an) & (d.kind == "none")]
    s["none_n"] = int(len(none))
    s["none_ring"] = int(none.ring.sum())
    s["none_locked_any"] = int(none.locked_any.sum())
    s["none_locked_any_ub95"] = upper95(int(none.locked_any.sum()), len(none))
    cr = g[g.kind == "clock_ring"]
    s["clock_ring_A80_ring"] = a80(cr, "ring")
    s["clock_ring_A80_locked"] = a80(cr, "locked_any")
    s["clock_ring_rates"] = {float(r.amp): round(r.ring, 2) for r in cr.itertuples()}
    ln = g[g.kind == "clock_line"]
    s["line_called_ring"] = {float(r.amp): round(r.ring, 2) for r in ln.itertuples()}
    s["line_locked"] = {float(r.amp): round(r.locked_any, 2) for r in ln.itertuples()}
    ac = d[(d.region == reg) & (d.analysis == an) & (d.kind == "acoustic")]
    s["acoustic_ring"] = {float(a): f"{int(x.ring.sum())}/{len(x)}" for a, x in ac.groupby("amp")}
    s["acoustic_locked_any"] = {float(a): f"{int(x.locked_any.sum())}/{len(x)}" for a, x in ac.groupby("amp")}
    s["acoustic_ring_all_ub95"] = upper95(int(ac.ring.sum()), len(ac))
    mx = d[(d.region == reg) & (d.analysis == an) & (d.kind == "mix_ac0.1_ring")]
    s["mix_ring"] = f"{int(mx.ring.sum())}/{len(mx)}"
    summ[f"{reg}/{an}"] = s
(HERE / "sweep_summary.json").write_text(json.dumps(summ, indent=1))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(1, 3, figsize=(16, 4.5), sharey=True)
for i, reg in enumerate(("SMC", "IFG", "STG")):
    for an, c in zip(("main", "trf300", "trf600", "const"), ("k", "C0", "C1", "C2")):
        g = rate[(rate.region == reg) & (rate.analysis == an) & (rate.kind == "clock_ring")].sort_values("amp")
        ax[i].plot(g.amp, g.ring, "o-", color=c, label=f"{an}: ring")
        ax[i].plot(g.amp, g.locked_any, ":", color=c)
    ax[i].axhline(0.8, color="grey", lw=0.6)
    ax[i].set(title=f"{reg}: planted clock ring (solid = ring, dotted = locked or ring)", xlabel="amplitude (channel SD)")
ax[0].set_ylabel("detection rate (20 seeds)")
ax[0].legend(fontsize=8)
fig.tight_layout()
fig.savefig(HERE / "sweep_summary.png", dpi=110)

for k, v in summ.items():
    print(k, json.dumps(v))
