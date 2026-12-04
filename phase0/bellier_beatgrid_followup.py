"""POST HOC follow-up to bellier_beatgrid.py (written after seeing its outputs).

A'. Is the +35 ms beat->onset-peak offset real or STFT smearing? Repeat Test A with
    STFT windows of 256, 512, 1024, 2048 samples (5.8-46 ms).
B'. Time-resolved 4/3 check: in sliding 20 s windows (5 s step), beat-warped
    onset spectrum power at 3/4, 1, 4/3, 2, 4 cyc/beat (rel. to window median), and
    the raw-time autocorrelation peak used in bellier_audit.py's tempo plot, to see
    what the earlier '130 bpm' windows correspond to.
Outputs: phase0/bellier_beatgrid_followup.{json,png}
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import wavfile
from scipy.signal import stft

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "phase0"
g = pd.read_csv(OUT / "bellier_beatgrid.csv")
t_beat = g.time_s.to_numpy()
music = g.in_music.to_numpy().astype(bool)

sr, x = wavfile.read(ROOT / "data/raw/bellier/thewall1.wav")
x = x.astype(np.float64)
if x.ndim > 1:
    x = x.mean(1)
x /= np.abs(x).max()
hop = int(round(sr / 200))  # 5 ms hop for finer lag resolution


def envelope(nper):
    f, tt, Z = stft(x, sr, nperseg=nper, noverlap=nper - hop, boundary=None, padded=False)
    S = np.log1p(100 * np.abs(Z))
    fl = np.maximum(np.diff(S, axis=1), 0).sum(0)
    return tt[1:], (fl - fl.mean()) / fl.std()


lags = np.arange(-0.15, 0.1501, 0.0025)
resA = {}
for nper in (256, 512, 1024, 2048):
    te, e = envelope(nper)
    prof = np.array([np.interp(t_beat[music] + L, te, e).mean() for L in lags])
    resA[nper] = {"win_ms": 1000 * nper / sr, "best_lag_ms": float(1000 * lags[np.argmax(prof)]),
                  "peak_z": float(prof.max()), "prof": prof}
    # onset-rise time: lag where profile first exceeds half its peak (before the peak)
    k = np.argmax(prof)
    half = prof[:k + 1] < prof.min() + 0.5 * (prof[k] - prof.min())
    resA[nper]["half_rise_lag_ms"] = float(1000 * lags[np.where(half)[0][-1] + 1]) if half.any() else None
    if nper == 512:
        te512, e512 = te, e

# ---- B': sliding-window 4/3 check (use 1024 env resampled to beat phase)
te, e = envelope(1024)
SPB = 16
ph = np.arange(0, len(t_beat) - 1, 1 / SPB)
tph = np.interp(ph, np.arange(len(t_beat)), t_beat)
eph = np.interp(tph, te, e)
fs_e = 1 / np.median(np.diff(te))
rows = []
for a in np.arange(10, 172, 5.0):
    b = a + 20
    m = (tph >= a) & (tph < b)
    y = eph[m] - eph[m].mean()
    n = len(y)
    P = np.abs(np.fft.rfft(y * np.hanning(n), n=8 * n)) ** 2
    fr = np.fft.rfftfreq(8 * n, d=1 / SPB)
    ref = np.median(P[(fr > 0.2) & (fr < 4.5)])
    bp = {k: float(P[(fr > v - 0.04) & (fr < v + 0.04)].max() / ref)
          for k, v in {"3_4": 0.75, "1": 1, "4_3": 4 / 3, "2": 2, "4": 4}.items()}
    # raw-time autocorr peak, 0.3-1.0 s (as in bellier_audit tempo plot)
    mr = (te >= a) & (te < b)
    yr = e[mr] - e[mr].mean()
    ac = np.correlate(yr, yr, "full")[len(yr) - 1:]
    ac /= ac[0]
    ls = np.arange(len(ac)) / fs_e
    w = (ls > 0.3) & (ls < 1.0)
    pk = ls[w][np.argmax(ac[w])]
    # autocorr at specific lags expressed in beats
    ibi = np.median(np.diff(t_beat[(t_beat >= a) & (t_beat < b)]))
    acl = {f"ac_{k}beat": float(np.interp(v * ibi, ls, ac)) for k, v in
           {"0.5": 0.5, "0.75": 0.75, "1": 1.0}.items()}
    rows.append({"t0": a, "t1": b, "hand_bpm": 60 / ibi, "ac_peak_bpm": 60 / pk, **bp, **acl})
dfB = pd.DataFrame(rows)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
for nper, r in resA.items():
    ax[0].plot(lags * 1000, r["prof"], label=f"{r['win_ms']:.0f} ms win: peak {r['best_lag_ms']:.0f} ms")
ax[0].axvline(0, color="k", lw=0.8)
ax[0].set(xlabel="lag after hand-mapped beat (ms)", ylabel="mean onset z", title="A': offset vs STFT window")
ax[0].legend(fontsize=8)
mid = (dfB.t0 + dfB.t1) / 2
for k in ("3_4", "1", "4_3", "2", "4"):
    ax[1].semilogy(mid, dfB[k], label=f"{k.replace('_','/')} cyc/beat")
ax[1].axvspan(65, 125, color="orange", alpha=0.1)
ax[1].set(xlabel="window centre (s)", ylabel="power / median", title="B': beat-warped spectral peaks (20 s windows)")
ax[1].legend(fontsize=8)
ax[2].plot(mid, dfB.ac_peak_bpm, "o-", label="raw autocorr peak (0.3-1 s)")
ax[2].plot(mid, dfB.hand_bpm, "s-", label="hand map")
for v in (100, 133.3, 200):
    ax[2].axhline(v, color="k", ls=":", lw=0.6)
ax[2].set(xlabel="window centre (s)", ylabel="bpm", title="What the '130 bpm' windows are")
ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig(OUT / "bellier_beatgrid_followup.png", dpi=120)

out = {"A_offset_by_window": {k: {kk: vv for kk, vv in v.items() if kk != "prof"} for k, v in resA.items()},
       "B_sliding": dfB.round(3).to_dict("records")}
(OUT / "bellier_beatgrid_followup.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out["A_offset_by_window"], indent=1))
print(dfB.round(2).to_string())
