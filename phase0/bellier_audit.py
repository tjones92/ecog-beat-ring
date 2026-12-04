"""Phase 0 audit of the Bellier et al. (2023) Pink Floyd ECoG release (Zenodo 7876019).

Reads only the 29 electrode-coordinate files and the song WAV; no neural data.
Outputs: phase0/bellier_coverage.csv, phase0/bellier_tempo.json, phase0/bellier_tempo.png
Run from the project folder:
    <python> -I phase0/bellier_audit.py
"""
import json
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.signal as ss
from scipy.io import wavfile

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/bellier"
OUT = ROOT / "phase0"


def coverage():
    rows = []
    for f in sorted(RAW.glob("P*_MNI_electrode_coordinates.mat"), key=lambda p: int(p.name[1:].split("_")[0])):
        e = sio.loadmat(f)["elec_mni_frvr"][0, 0]
        pos = np.asarray(e["elecpos"], float)
        labels = [str(np.ravel(x)[0]) if np.size(x) else "unknown" for x in np.ravel(e["anatLabels"])]
        pid = f.name.split("_")[0]
        for (x, y, z), lab in zip(pos, labels):
            rows.append(dict(patient=pid, x=x, y=y, z=z, label=lab))
    df = pd.DataFrame(rows)
    lab = df.label.str.replace(r"^ctx-[lr]h-", "", regex=True)
    df["region"] = np.select(
        [lab.eq("superiortemporal") | lab.eq("transversetemporal"),
         lab.eq("precentral") | lab.eq("postcentral"),
         lab.isin(["parsopercularis", "parstriangularis", "parsorbitalis"]),
         lab.isin(["paracentral", "caudalanteriorcingulate", "posteriorcingulate", "precuneus", "medialorbitofrontal"])],
        ["STG", "SMC", "IFG", "medial"], default="other")
    # SMA/pre-SMA screen, same box as the ds006910 audit (|x|<=15, -25<=y<=30, z>=40)
    df["sma_box"] = (df.x.abs() <= 15) & df.y.between(-25, 30) & (df.z >= 40)
    df["hemi"] = np.where(df.x < 0, "L", "R")
    df.to_csv(OUT / "bellier_electrodes.csv", index=False)
    per = df.groupby("patient").agg(n=("x", "size"), hemi=("hemi", lambda h: "".join(sorted(set(h)))),
                                    STG=("region", lambda r: (r == "STG").sum()),
                                    SMC=("region", lambda r: (r == "SMC").sum()),
                                    IFG=("region", lambda r: (r == "IFG").sum()),
                                    medial=("region", lambda r: (r == "medial").sum()),
                                    sma_box=("sma_box", "sum"),
                                    min_abs_x=("x", lambda x: float(np.abs(x).min())))
    per.to_csv(OUT / "bellier_coverage.csv")
    return df, per


def tempo():
    fs, x = wavfile.read(RAW / "thewall1.wav")
    x = x.astype(float)
    if x.ndim > 1:
        x = x.mean(1)
    x /= np.abs(x).max()
    hop = int(fs * 0.01)                                     # 100 Hz envelope, same rate as the HFA
    f, t, S = ss.stft(x, fs, nperseg=2048, noverlap=2048 - hop, boundary=None, padded=False)
    logS = np.log1p(1000 * np.abs(S))
    flux = np.maximum(np.diff(logS, axis=1), 0).sum(0)
    flux = flux - ss.medfilt(flux, 51)
    flux = np.maximum(flux, 0)
    env_t = t[1:]
    fr = 1 / np.median(np.diff(env_t))

    def bpm_of(seg):
        seg = seg - seg.mean()
        ac = np.correlate(seg, seg, "full")[len(seg) - 1:]
        lags = np.arange(len(ac)) / fr
        ok = (lags >= 60 / 200) & (lags <= 60 / 60)
        i = np.argmax(ac[ok])
        lag = lags[ok][i]
        # parabolic refinement
        j = np.where(ok)[0][i]
        y0, y1, y2 = ac[j - 1], ac[j], ac[j + 1]
        d = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
        return 60 / ((j + d) / fr)

    whole = bpm_of(flux)
    win, step = int(20 * fr), int(5 * fr)
    local = [(env_t[s + win // 2], bpm_of(flux[s:s + win])) for s in range(0, len(flux) - win, step)]
    res = dict(sample_rate_hz=int(fs), duration_s=round(len(x) / fs, 2), bpm_whole=round(float(whole), 2),
               bpm_20s_windows_median=round(float(np.median([b for _, b in local])), 2),
               bpm_20s_windows_range=[round(float(min(b for _, b in local)), 2), round(float(max(b for _, b in local)), 2)],
               beats_estimate=int(round(len(x) / fs * whole / 60)))
    json.dump(res, open(OUT / "bellier_tempo.json", "w"), indent=1)
    fig, ax = plt.subplots(2, 1, figsize=(9, 5))
    ax[0].plot(env_t, flux, lw=0.5)
    ax[0].set_title("Onset envelope (spectral flux, 100 Hz)")
    ax[1].plot([a for a, _ in local], [b for _, b in local], "o-")
    ax[1].axhline(whole, ls="--", color="k")
    ax[1].set_ylabel("bpm (20 s windows)")
    ax[1].set_xlabel("time (s)")
    fig.tight_layout()
    fig.savefig(OUT / "bellier_tempo.png", dpi=120)
    return res


if __name__ == "__main__":
    df, per = coverage()
    print(per.to_string())
    print("\nelectrodes", len(df), "patients", df.patient.nunique(), Counter(df.hemi))
    print("by region", df.region.value_counts().to_dict())
    print("SMA box electrodes", int(df.sma_box.sum()), "patients with any", int((per.sma_box > 0).sum()))
    print("electrodes with |x|<=15:", int((df.x.abs() <= 15).sum()))
    print("medial labels", df[df.region == "medial"].label.value_counts().to_dict())
    print(tempo())
