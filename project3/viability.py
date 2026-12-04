"""Project 3 viability (EXPLORATORY, 2026-12-04): can the Project 1/2 machinery see rotational
population dynamics in ds006910 ECoG at all? Event-locked (not periodic) trajectories.

For one patient: good/good bipolar pairs by region (Phase 0 coordinate boxes); 70-110 Hz log power
(below the 120 Hz line harmonic), 100 Hz; per-trial baseline = -0.6..-0.2 s before stimulus onset (401).
Power: 10 ms bin means of the 70-110 Hz analytic power, log, 20 Hz low-pass.
Trajectory = trial-average in a window around an event, treated as a path; the Project 1 evaluate()
(verbatim) gives held-out PCA plane, held-out signed area of the closed path with trial sign flips,
and held-out time decoding (vs per-trial circular offset null). Halves = trial parity.

Patients looked at here become a DISCOVERY set: they are excluded from any later confirmatory test.
python -I project3/viability.py sub-075
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "phase1"))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import mne  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.signal as ss  # noqa: E402
from p1core_project1 import evaluate, offset_draws, p_value  # noqa: E402

mne.set_log_level("ERROR")
SUB = sys.argv[1] if len(sys.argv) > 1 else "sub-075"
BASE = ROOT / "data/raw/ds006910" / SUB
OUT = ROOT / "project3"
FS = 100
WINDOWS = {  # name: (event, region set, start, stop)
    "motor_resp": ("501", ("precentral", "SMA"), -0.6, 0.4),
    "motor_resp_pre": ("501", ("precentral", "SMA"), -0.8, 0.0),
    "sma_resp": ("501", ("SMA",), -0.6, 0.4),
    "sma_resp_pre": ("501", ("SMA",), -0.8, 0.0),
    "stg_stim": ("401", ("STG",), -0.1, 0.9),
    "stg_resp": ("501", ("STG",), -0.6, 0.4),
}


def region(x, y, z):  # Phase 0 boxes (ds006910_subject_audit.py)
    if abs(x) <= 15 and -25 <= y <= 30 and z >= 40:
        return "SMA"
    if abs(x) >= 50 and -50 <= y <= 10 and -12 <= z <= 12:
        return "STG"
    if abs(x) >= 35 and -25 <= y <= 5 and 20 <= z <= 65:
        return "precentral"
    if abs(x) >= 35 and 5 <= y <= 40 and -5 <= z <= 30:
        return "IFG"
    if abs(x) <= 15:
        return "medial-other"
    return "other"


def load():
    sig, meta, events = [], [], None
    seen = set()
    for ses_dir in sorted(BASE.glob("ses-*")):
        ie = ses_dir / "ieeg"
        edf = next(ie.glob("*_ieeg.edf"))
        el = pd.read_csv(next(ie.glob("*_electrodes.tsv")), sep="\t").set_index("name")
        ch = pd.read_csv(next(ie.glob("*_channels.tsv")), sep="\t").set_index("name")
        status = ch.status.to_dict() if "status" in ch else {}
        raw = mne.io.read_raw_edf(edf, preload=False)
        ann = raw.annotations
        ev = pd.DataFrame(dict(t=ann.onset, code=[d.replace("Trigger-", "") for d in ann.description]))
        events = ev if events is None else events
        picks = []
        for p in raw.ch_names:
            if not p.startswith("POL ") or "-" not in p or p in seen:
                continue
            a, b = p[4:].split("-")
            if a not in el.index or b not in el.index:
                continue
            if status.get(a, el.loc[a].get("status", "good")) != "good" or status.get(b, el.loc[b].get("status", "good")) != "good":
                continue
            xyz = (el.loc[a, ["x", "y", "z"]].astype(float).values + el.loc[b, ["x", "y", "z"]].astype(float).values) / 2
            r = region(*xyz)
            if r in ("precentral", "SMA", "STG"):
                picks.append(p)
                meta.append(dict(pair=p, region=r, x=xyz[0], y=xyz[1], z=xyz[2], session=ses_dir.name))
                seen.add(p)
        if not picks:
            continue
        fs0 = raw.info["sfreq"]
        data = raw.get_data(picks=picks).astype(np.float64)
        del raw
        sos_l = ss.butter(4, [58, 62], "bandstop", fs=fs0, output="sos")
        sos = ss.butter(4, [70, 110], "bandpass", fs=fs0, output="sos")
        sos_s = ss.butter(2, 20, "lowpass", fs=FS, output="sos")
        step = int(round(fs0 / FS))
        for k in range(len(data)):
            x = ss.sosfiltfilt(sos, ss.sosfiltfilt(sos_l, data[k]))
            pw = np.abs(ss.hilbert(x)) ** 2
            m = len(pw) // step
            lp = np.log(pw[:m * step].reshape(m, step).mean(1))          # 10 ms bin means (positive), then log
            sig.append(ss.sosfiltfilt(sos_s, lp).astype(np.float32))
        del data
    n = min(len(s) for s in sig)
    return np.array([s[:n] for s in sig]).T, pd.DataFrame(meta), events


X, meta, ev = load()
seq = "".join({"401": "S", "402": "O", "501": "R"}.get(c, "?") for c in ev.code)
import re  # noqa: E402

tri = [dict(t401=ev.t.iloc[m.start()], t501=ev.t.iloc[m.start() + 2]) for m in re.finditer("SOR", seq)]
print(f"{SUB}: {len(tri)} trials; pairs by region: {meta.region.value_counts().to_dict()}", flush=True)


def epochs(event, regs, a, b):
    c = np.flatnonzero(meta.region.isin(regs).to_numpy())
    n = int(round((b - a) * FS))
    E = []
    for t in tri:
        base = X[int((t["t401"] - 0.6) * FS):int((t["t401"] - 0.2) * FS), c].mean(0)
        i0 = int(round((t[f"t{event}"] + a) * FS))
        E.append(X[i0:i0 + n, c] - base)
    E = np.array(E)                              # (trials, time, ch)
    return E / E.reshape(-1, len(c)).std(0), c


res, figs = {}, []
rng = np.random.default_rng(20261204)
for name, (event, regs, a, b) in WINDOWS.items():
    E, c = epochs(event, regs, a, b)
    if len(c) < 3:
        res[name] = dict(n_ch=int(len(c)), note="too few channels")
        continue
    TA = E[None]
    n_tr = E.shape[0]
    w, half, grp = np.ones(n_tr), np.arange(n_tr) % 2, np.zeros(n_tr, int)
    obs = evaluate(TA, w, half, grp, "pca", 2000)
    off = evaluate(offset_draws(TA, rng, 200), w, half, grp, "pca", 1)
    # descriptive: peak latency of each channel's trial-average (sequence spread)
    avg = E.mean(0)
    lat = a + np.argmax(np.abs(avg), 0) / FS
    res[name] = dict(n_ch=int(len(c)), n_trials=int(n_tr),
                     area=obs["area"][0].tolist(), p_area=obs["area_signflip_p"][0].tolist(),
                     rotation=obs["rotation"][0].tolist(), axis_ratio=obs["axis_ratio"][0].tolist(),
                     decoding=obs["decoding"][0].tolist(),
                     p_dec_offset=p_value(obs["decoding"][0], off["decoding"]).tolist(),
                     peak_latency_s_q10_q50_q90=np.quantile(lat, [0.1, 0.5, 0.9]).round(3).tolist())
    print(name, json.dumps(res[name]), flush=True)
    # held-out trajectory for display: plane from odd trials, path from even trials
    P0 = E[half == 1].mean(0)
    P0 = P0 - P0.mean(0)
    V = np.linalg.svd(P0, full_matrices=False)[2][:2].T
    P1 = E[half == 0].mean(0)
    figs.append((name, (P1 - P1.mean(0)) @ V / np.sqrt(len(c)), a, b))

(OUT / f"viability_{SUB}.json").write_text(json.dumps(res, indent=1))
fig, ax = plt.subplots(1, len(figs), figsize=(4 * len(figs), 3.6), squeeze=False)
ax = ax[0]
for k, (name, Y, a, b) in enumerate(figs):
    t = np.linspace(a, b, len(Y), endpoint=False)
    sc = ax[k].scatter(Y[:, 0], Y[:, 1], c=t, cmap="viridis", s=10)
    ax[k].plot(Y[:, 0], Y[:, 1], color="grey", lw=0.6)
    i0 = np.argmin(np.abs(t))
    ax[k].plot(Y[i0, 0], Y[i0, 1], "r*", ms=10)
    ax[k].set_title(f"{name}\narea p={res[name]['p_area'][0]:.3f}/{res[name]['p_area'][1]:.3f}", fontsize=8)
    ax[k].set_aspect("equal", adjustable="datalim")
    plt.colorbar(sc, ax=ax[k], fraction=0.04, label="s from event")
fig.suptitle(f"{SUB}: held-out trajectories (plane: odd trials; path: even trials; * = event) - EXPLORATORY", fontsize=9)
fig.tight_layout()
fig.savefig(OUT / f"viability_{SUB}.png", dpi=110)
