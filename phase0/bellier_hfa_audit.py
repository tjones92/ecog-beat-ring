"""Phase 0 step 2 (+ step 4 input): audit the released HFA .mat files.

Checks, written before summarizing any HFA values:
  1. Integrity: every P*_HFA_data.mat has ecog (n_samp, n_ch) double and artifacts
     (n_samp, n_ch) logical; n_samp == 19072 (190.72 s at 100 Hz); dataInfo.fs == 100.
  2. Channels vs coordinates: n_ch == number of coordinate rows per patient
     (P*_MNI_electrode_coordinates.mat, elecpos). Report any mismatch.
  3. Bad channels: dataInfo lists idxRefElec, idxNoisyElecs, idxEpilepticElecs
     (MATLAB 1-based assumed). Count 'clean' = all minus (ref U noisy U epileptic) and
     compare the total to the paper's 2,379. Expect bad channels to be marked, not removed.
  4. Values: NaN/Inf count; per channel mean, SD, median, MAD (expect ~0 / ~1-scale if
     robust scaling was applied); artifact-mask fraction per channel and in time.
  5. Stimulus spectrograms: shapes and that their time axis has 19072 samples.
  6. Block length (step 4): per clean channel, autocorrelation of HFA (artifact samples
     set to the channel median) up to 30 s. Report, per region, the median lag at which
     |ac| first falls below 0.1 and 0.05, and the 95th percentile across channels.
     Rule (fixed now): minimum block length = smallest whole number of bars (2.4 s/bar)
     >= the 95th-percentile 0.05-crossing lag across all clean channels, and >= 2 bars.
Memory: one patient file loaded at a time.
Outputs: phase0/bellier_hfa_audit.json, bellier_hfa_channels.csv, bellier_hfa_audit.png
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/bellier"
OUT = ROOT / "phase0"
N_SAMP, FS, BAR_S = 19072, 100, 4 * 60 / 99.5
MAXLAG = 30 * FS

cov = pd.read_csv(OUT / "bellier_electrodes.csv") if (OUT / "bellier_electrodes.csv").exists() else None


def as_idx(v):
    a = np.atleast_1d(np.asarray(v)).ravel()
    return [int(i) for i in a if np.size(a)]


def coords(p):
    e = sio.loadmat(RAW / f"P{p}_MNI_electrode_coordinates.mat")["elec_mni_frvr"][0, 0]
    pos = np.asarray(e["elecpos"], float)
    labels = [str(np.ravel(x)[0]) if np.size(x) else "unknown" for x in np.ravel(e["anatLabels"])]
    return pos, labels


def region_of(lab):
    # same mapping as bellier_audit.py (strip FreeSurfer ctx-lh-/ctx-rh- prefix)
    import re
    lab = re.sub(r"^ctx-[lr]h-", "", lab)
    if lab in ("paracentral", "caudalanteriorcingulate", "posteriorcingulate", "precuneus",
               "medialorbitofrontal"):
        return "medial"
    if lab in ("superiortemporal", "transversetemporal"):
        return "STG"
    if lab in ("precentral", "postcentral"):
        return "SMC"
    if lab in ("parsopercularis", "parstriangularis", "parsorbitalis"):
        return "IFG"
    return "other"


def first_cross(ac, thr):
    w = np.where(np.abs(ac) < thr)[0]
    return w[0] / FS if len(w) else np.nan


rows, pat, issues = [], [], []
ac_mean = {}
for p in range(1, 30):
    f = RAW / f"P{p}_HFA_data.mat"
    d = sio.loadmat(f, squeeze_me=True, struct_as_record=False)
    X, A, info = d["ecog"], d["artifacts"].astype(bool), d["dataInfo"]
    pos, labels = coords(p)
    n_samp, n_ch = X.shape
    ref = as_idx(info.idxRefElec)
    noisy = as_idx(info.idxNoisyElecs)
    epi = as_idx(info.idxEpilepticElecs)
    bad = sorted(set(ref) | set(noisy) | set(epi))
    if n_samp != N_SAMP:
        issues.append(f"P{p}: n_samp {n_samp}")
    if int(info.fs) != FS:
        issues.append(f"P{p}: fs {info.fs}")
    if n_ch != len(pos):
        issues.append(f"P{p}: n_ch {n_ch} != n_coords {len(pos)}")
    if any(i < 1 or i > n_ch for i in bad):
        issues.append(f"P{p}: bad index out of 1..{n_ch}: {bad}")
    n_nan = int((~np.isfinite(X)).sum())
    pat.append({"patient": p, "n_samp": n_samp, "n_ch": n_ch, "n_coords": len(pos),
                "fs": int(info.fs), "laterality": str(info.implantationLaterality),
                "ref": ref, "noisy": noisy, "epileptic": epi, "n_bad": len(bad),
                "n_clean": n_ch - len(bad), "n_nonfinite": n_nan,
                "artifact_frac": float(A.mean()),
                "artifact_frac_any_ch_in_time": float(A.any(1).mean())})
    for c in range(n_ch):
        x = X[:, c].astype(float)
        a = A[:, c]
        lab = labels[c] if c < len(labels) else "unknown"
        clean = (c + 1) not in bad
        r = {"patient": p, "ch": c + 1, "label": lab, "region": region_of(lab), "clean": clean,
             "is_ref": (c + 1) in ref, "is_noisy": (c + 1) in noisy, "is_epileptic": (c + 1) in epi,
             "x": pos[c, 0] if c < len(pos) else np.nan,
             "y": pos[c, 1] if c < len(pos) else np.nan,
             "z": pos[c, 2] if c < len(pos) else np.nan,
             "mean": float(np.nanmean(x)), "sd": float(np.nanstd(x)),
             "median": float(np.nanmedian(x)),
             "mad": float(np.nanmedian(np.abs(x - np.nanmedian(x)))),
             "min": float(np.nanmin(x)), "max": float(np.nanmax(x)),
             "artifact_frac": float(a.mean()), "all_zero": bool(np.all(x == 0))}
        if clean and np.isfinite(x).all() and x.std() > 0:
            y = x.copy()
            y[a] = np.median(x)
            y = y - y.mean()
            n = len(y)
            F = np.fft.rfft(y, 2 * n)
            ac = np.fft.irfft(np.abs(F) ** 2)[:MAXLAG + 1]
            ac /= ac[0]
            r["ac_cross_0.1_s"] = first_cross(ac, 0.1)
            r["ac_cross_0.05_s"] = first_cross(ac, 0.05)
            r["ac_at_1beat"] = float(ac[int(round(60 / 99.5 * FS))])
            r["ac_at_1bar"] = float(ac[int(round(BAR_S * FS))])
            ac_mean.setdefault(r["region"], []).append(ac)
        rows.append(r)
    del d, X, A
    print(f"P{p}: {n_samp}x{n_ch}, coords {len(pos)}, bad {len(bad)}, nonfinite {n_nan}", flush=True)

ch = pd.DataFrame(rows)
pt = pd.DataFrame(pat)
ch.to_csv(OUT / "bellier_hfa_channels.csv", index=False)

# ---- stimulus spectrograms
stim = {}
for nm in ("thewall1_stim32.mat", "thewall1_stim128.mat"):
    s = sio.whosmat(RAW / nm)
    stim[nm] = [(v, list(shape), cls) for v, shape, cls in s]

# ---- block length
cl = ch[ch.clean & ch["ac_cross_0.05_s"].notna()]
by_region = {}
for reg, g in cl.groupby("region"):
    by_region[reg] = {"n": int(len(g)),
                      "median_cross_0.1_s": float(g["ac_cross_0.1_s"].median()),
                      "median_cross_0.05_s": float(g["ac_cross_0.05_s"].median()),
                      "p95_cross_0.05_s": float(g["ac_cross_0.05_s"].quantile(0.95)),
                      "median_ac_1beat": float(g.ac_at_1beat.median()),
                      "median_ac_1bar": float(g.ac_at_1bar.median())}
p95_all = float(cl["ac_cross_0.05_s"].quantile(0.95))
n_never = int((ch.clean & ch["ac_cross_0.05_s"].isna() & ch["ac_at_1beat"].notna()).sum())
min_bars = max(2, int(np.ceil(p95_all / BAR_S)))

summary = {
    "issues": issues,
    "totals": {"n_patients": len(pt), "n_ch": int(pt.n_ch.sum()), "n_coords": int(pt.n_coords.sum()),
               "n_clean": int(pt.n_clean.sum()), "paper_clean": 2379,
               "n_ref": int(sum(len(r) for r in pt.ref)), "n_noisy": int(sum(len(r) for r in pt.noisy)),
               "n_epileptic": int(sum(len(r) for r in pt.epileptic)),
               "n_nonfinite": int(pt.n_nonfinite.sum()),
               "artifact_frac_mean": float(pt.artifact_frac.mean()),
               "n_all_zero_ch": int(ch.all_zero.sum())},
    "clean_by_region": ch[ch.clean].region.value_counts().to_dict(),
    "scaling_clean": {k: float(ch[ch.clean][k].median()) for k in ("mean", "sd", "median", "mad")},
    "stim": stim,
    "block_length": {"by_region": by_region, "p95_cross_0.05_all_s": p95_all,
                     "n_clean_never_below_0.05_in_30s": n_never,
                     "bar_s": BAR_S, "min_block_bars_rule": min_bars,
                     "min_block_s": min_bars * BAR_S},
    "patients": pt.to_dict("records"),
}
(OUT / "bellier_hfa_audit.json").write_text(json.dumps(summary, indent=1, default=str))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
lag = np.arange(MAXLAG + 1) / FS
for reg, acs in ac_mean.items():
    m = np.median(np.array(acs), 0)
    ax[0].plot(lag, m, label=f"{reg} (n={len(acs)})")
ax[0].axhline(0.05, color="k", ls=":", lw=0.6)
for k in range(1, 13):
    ax[0].axvline(k * BAR_S, color="grey", lw=0.3)
ax[0].set(xlim=(0, 30), xlabel="lag (s); grey = bar lines", ylabel="median autocorr",
          title="HFA autocorrelation, clean channels")
ax[0].legend(fontsize=8)
ax[1].hist(cl["ac_cross_0.05_s"], bins=60)
ax[1].axvline(p95_all, color="r")
ax[1].set(xlabel="first lag |ac| < 0.05 (s)", ylabel="channels", title=f"95th pct = {p95_all:.1f} s")
ax[2].bar(pt.patient, pt.n_clean, label="clean")
ax[2].bar(pt.patient, pt.n_bad, bottom=pt.n_clean, label="ref/noisy/epileptic")
ax[2].set(xlabel="patient", ylabel="channels", title="Channels per patient")
ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig(OUT / "bellier_hfa_audit.png", dpi=120)
print(json.dumps({k: v for k, v in summary.items() if k != "patients"}, indent=1, default=str))
