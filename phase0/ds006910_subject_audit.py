"""Phase 0 audit of one ds006910 subject (default sub-075, the median-size subject).

Checks: EDF channels vs BIDS sidecars, bipolar pair locations, event codes and trial timing,
DC channels, line noise, and a first look at overt-speech EMG in high-gamma around response onset.
No hypothesis-relevant statistic (no trajectories, no rotation measure) is computed.

    <python> -I phase0/ds006910_subject_audit.py [sub-075]
"""
import json
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mne
import numpy as np
import pandas as pd
import scipy.signal as ss

mne.set_log_level("ERROR")
ROOT = Path(__file__).resolve().parents[1]
SUB = sys.argv[1] if len(sys.argv) > 1 else "sub-075"
BASE = ROOT / "data/raw/ds006910" / SUB
OUT = ROOT / "phase0"


def region(x, y, z):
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


def main():
    report = dict(subject=SUB, sessions=[])
    trials = []
    pair_rows = None
    first_pairs = None
    onsets_by_session = {}
    psd_acc, emg = [], []
    for ses_dir in sorted(BASE.glob("ses-*")):
        ses = ses_dir.name
        ieeg = ses_dir / "ieeg"
        edf = next(ieeg.glob("*_ieeg.edf"))
        el = pd.read_csv(next(ieeg.glob("*_electrodes.tsv")), sep="\t").set_index("name")
        ch = pd.read_csv(next(ieeg.glob("*_channels.tsv")), sep="\t").set_index("name")
        raw = mne.io.read_raw_edf(edf, preload=True)
        names = raw.ch_names
        pairs = [n for n in names if re.match(r"POL [A-Z]+\d+-[A-Z]+\d+$", n)]
        other = [n for n in names if n not in pairs]
        rows = []
        for p in pairs:
            a, b = p[4:].split("-")
            if a in el.index and b in el.index:
                xyz = (el.loc[a, ["x", "y", "z"]].astype(float).values + el.loc[b, ["x", "y", "z"]].astype(float).values) / 2
                dist = float(np.linalg.norm(el.loc[a, ["x", "y", "z"]].astype(float).values - el.loc[b, ["x", "y", "z"]].astype(float).values))
            else:
                xyz, dist = (np.nan,) * 3, np.nan
            rows.append(dict(pair=p, a=a, b=b, x=xyz[0], y=xyz[1], z=xyz[2], contact_dist_mm=dist,
                             status_a=ch.status.get(a), status_b=ch.status.get(b),
                             region=region(*xyz) if np.isfinite(xyz[0]) else "unmapped"))
        pr = pd.DataFrame(rows)
        pr["session"] = ses
        first_pairs = list(pr.pair) if pair_rows is None else first_pairs
        pair_rows = pr if pair_rows is None else pd.concat([pair_rows, pr], ignore_index=True)
        onsets_by_session[ses] = np.asarray(raw.annotations.onset)
        # events
        ann = raw.annotations
        ev = pd.DataFrame(dict(t=ann.onset, code=[d.replace("Trigger-", "") for d in ann.description]))
        seq = "".join({"401": "S", "402": "O", "501": "R"}.get(c, "?") for c in ev.code)
        ok = [m.start() for m in re.finditer("SOR", seq)]
        for i in ok:
            t401, t402, t501 = ev.t.iloc[i:i + 3]
            trials.append(dict(session=ses, t401=t401, stim_dur=t402 - t401, rt_from_offset=t501 - t402))
        # DC channels: describe
        dc = {}
        for n in other:
            x = raw.get_data(picks=[n])[0]
            dc[n] = dict(min=float(x.min()), max=float(x.max()), n_unique=int(len(np.unique(np.round(x, 9)))))
        # line noise: median PSD across bipolar channels, task period
        fs_ = raw.info["sfreq"]
        dur_ = float(raw.times[-1])
        data = (raw.get_data(picks=pairs) * 1e6).astype(np.float32)
        del raw  # keep memory low (7 GB machine)
        P = []
        for row in data:
            f, p_ = ss.welch(row, fs=fs_, nperseg=2048)
            P.append(p_)
        psd_acc.append(np.median(np.array(P), axis=0))
        # EMG look: per pair, high-gamma (70-110) and very-high (200-300) power change around 501 vs pre-401 baseline
        fs = fs_
        b70 = ss.butter(4, [70, 110], "bandpass", fs=fs, output="sos")
        b200 = ss.butter(4, [200, 300], "bandpass", fs=fs, output="sos")
        hg = np.empty_like(data)
        vh = np.empty_like(data)
        for k in range(len(data)):
            hg[k] = np.abs(ss.hilbert(ss.sosfiltfilt(b70, data[k]))) ** 2
            vh[k] = np.abs(ss.hilbert(ss.sosfiltfilt(b200, data[k]))) ** 2
        tri = [t for t in trials if t["session"] == ses]
        def win(sig, t0, a, b):
            i0, i1 = int((t0 + a) * fs), int((t0 + b) * fs)
            return sig[:, i0:i1].mean(1)
        base_hg = np.mean([win(hg, t["t401"], -0.6, -0.2) for t in tri], 0)
        base_vh = np.mean([win(vh, t["t401"], -0.6, -0.2) for t in tri], 0)
        resp_hg = np.mean([win(hg, t["t401"] + t["stim_dur"] + t["rt_from_offset"], 0.0, 0.5) for t in tri], 0)
        resp_vh = np.mean([win(vh, t["t401"] + t["stim_dur"] + t["rt_from_offset"], 0.0, 0.5) for t in tri], 0)
        stim_hg = np.mean([win(hg, t["t401"], 0.0, 0.5) for t in tri], 0)
        stim_vh = np.mean([win(vh, t["t401"], 0.0, 0.5) for t in tri], 0)
        emg.append(pd.DataFrame(dict(pair=pairs, session=ses,
                                     hg_stim=10 * np.log10(stim_hg / base_hg), vh_stim=10 * np.log10(stim_vh / base_vh),
                                     hg_resp=10 * np.log10(resp_hg / base_hg), vh_resp=10 * np.log10(resp_vh / base_vh))))
        report["sessions"].append(dict(session=ses, duration_s=round(dur_, 1), n_channels=len(names),
                                       n_bipolar=len(pairs), other_channels=other, dc=dc,
                                       event_counts=ev.code.value_counts().to_dict(), complete_trials=len(ok),
                                       sequence_ok=seq == "SOR" * (len(seq) // 3),
                                       tsv_electrodes=len(el), tsv_status=ch.status.value_counts().to_dict(),
                                       pairs_identical_to_ses1=list(pr.pair) == first_pairs))
    T = pd.DataFrame(trials)
    ref = next(iter(onsets_by_session.values()))
    report["sessions_share_identical_event_times"] = all(
        len(v) == len(ref) and np.allclose(v, ref) for v in onsets_by_session.values())
    report["trials_rows_before_dedup"] = len(T)
    T = T.drop_duplicates(subset=["t401"]).reset_index(drop=True)
    E = pd.concat(emg)
    Em = E.groupby("pair")[["hg_stim", "vh_stim", "hg_resp", "vh_resp"]].mean().join(
        pair_rows.drop_duplicates("pair").set_index("pair"))
    report["unique_bipolar_channels"] = int(pair_rows.pair.nunique())
    report["trials_total"] = len(T)
    report["stim_dur_s"] = T.stim_dur.describe().round(3).to_dict()
    report["rt_from_offset_s"] = T.rt_from_offset.describe().round(3).to_dict()
    U = pair_rows.drop_duplicates("pair")
    report["pairs_by_region"] = U.region.value_counts().to_dict()
    report["pair_status"] = (U.status_a.astype(str) + "/" + U.status_b.astype(str)).value_counts().to_dict()
    report["contact_dist_mm"] = U.contact_dist_mm.describe().round(1).to_dict()
    report["monopolar_by_region"] = pd.Series([region(*v) for v in el[["x", "y", "z"]].astype(float).values]).value_counts().to_dict()
    report["monopolar_status_by_region"] = {f"{k[0]}|{k[1]}": int(v) for k, v in pd.DataFrame(dict(
        region=[region(*v) for v in el[["x", "y", "z"]].astype(float).values],
        status=ch.reindex(el.index).status.values)).value_counts().items()}
    report["monopolar_in_any_pair"] = int(len(set(U.a) | set(U.b)))
    Pm = np.median(np.array(psd_acc), 0)
    def peak(fq):
        i = np.argmin(np.abs(f - fq))
        nb = (np.abs(f - fq) > 3) & (np.abs(f - fq) < 10)
        return round(float(10 * np.log10(Pm[i] / np.median(Pm[nb]))), 1)
    report["line_noise_db_above_neighbours"] = {str(h): peak(h) for h in (60, 120, 180, 240)}
    report["emg_by_region_db"] = Em.groupby("region")[["hg_stim", "vh_stim", "hg_resp", "vh_resp"]].median().round(2).to_dict("index")
    report["pairs_vh_resp_gt_3db"] = Em[Em.vh_resp > 3][["region", "hg_resp", "vh_resp"]].round(2).reset_index().to_dict("records")
    json.dump(report, open(OUT / f"{SUB}_audit.json", "w"), indent=1, default=str)
    Em.round(3).to_csv(OUT / f"{SUB}_pairs.csv")
    T.round(4).to_csv(OUT / f"{SUB}_trials.csv", index=False)

    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    ax[0].semilogy(f, Pm)
    ax[0].set_xlim(0, 500)
    ax[0].set_title("median bipolar PSD")
    ax[0].set_xlabel("Hz")
    ax[1].hist(T.rt_from_offset, 30)
    ax[1].set_title("response onset − stimulus offset (s)")
    for reg, g in Em.groupby("region"):
        ax[2].scatter(g.hg_resp, g.vh_resp, label=reg, s=18)
    ax[2].axline((0, 0), slope=1, color="k", lw=0.6)
    ax[2].set_xlabel("70–110 Hz, 0–500 ms after 501 (dB vs baseline)")
    ax[2].set_ylabel("200–300 Hz (dB)")
    ax[2].legend(fontsize=7)
    ax[2].set_title("speech-onset EMG screen")
    fig.tight_layout()
    fig.savefig(OUT / f"{SUB}_audit.png", dpi=120)
    print(json.dumps(report, indent=1, default=str))


if __name__ == "__main__":
    main()
