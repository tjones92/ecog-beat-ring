"""Phase 1 design input (audio only, no neural data): how far can a beat clock be told apart from
the sound in this song?

Logic. Any beat-locked neural response is linearly predictable from a beat-periodic stimulus at some
lag, so an acoustic model fitted with long lags can absorb a clock. A clock and a sound-driven response
differ only where the acoustics vary from beat to beat: a clock stays constant on every beat, while an
acoustic response scales with that beat's acoustic input. This script measures that variation.

Acoustic representation: the authors' stim32 spectrogram (100 Hz, aligned to the HFA).
  onset  = half-wave-rectified log-spectral flux of stim32, z-scored over the song
  energy = log mean stim32 power
Per beat (usable beats 2..314, hand grid):
  on_beat_onset  = max onset in [beat - 40 ms, beat + 100 ms]   (covers the 35 ms map lead)
  off_beat_onset = median onset over the rest of that beat cycle
  accent         = on_beat_onset - off_beat_onset
  energy         = mean energy over the cycle
Block summaries (2-bar = 8-beat blocks; Phase 0 minimum):
  per-block 24-bin beat-phase acoustic profile; its across-block reliability
Outputs: phase1/acoustic_levers.{json,csv,png}
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "phase1"
FS, BINS, BLOCK_BEATS = 100, 24, 8

g = pd.read_csv(ROOT / "phase0/bellier_beatgrid.csv")
tb = g.time_s.to_numpy()
S = sio.loadmat(ROOT / "data/raw/bellier/thewall1_stim32.mat", squeeze_me=True)["stim32"]  # (19072, 32)
L = np.log(S + 1e-3)
flux = np.r_[0, np.maximum(np.diff(L, axis=0), 0).sum(1)]
onset = (flux - flux.mean()) / flux.std()
energy = np.log(S.mean(1) + 1e-6)
t = np.arange(len(S)) / FS

USE = np.arange(2, 315)  # beats with a following beat inside the recording (beat 314 ends at 190.90 > 190.72? see below)
USE = USE[tb[USE + 1] <= t[-1]] if (USE + 1).max() < len(tb) else USE
rows = []
for b in USE:
    a, e = tb[b], tb[b + 1]
    m_on = (t >= a - 0.04) & (t <= a + 0.10)
    m_cyc = (t >= a) & (t < e)
    m_off = m_cyc & ~m_on
    rows.append(dict(beat=b, time_s=a, bar=int(g.bar[b]), beat_in_bar=int(g.beat_in_bar[b]),
                     on=float(onset[m_on].max()), off=float(np.median(onset[m_off])),
                     energy=float(energy[m_cyc].mean())))
B = pd.DataFrame(rows)
B["accent"] = B.on - B.off
off_all = np.concatenate([onset[(t >= tb[b]) & (t < tb[b + 1]) & ~((t >= tb[b] - 0.04) & (t <= tb[b] + 0.10))]
                          for b in USE])
thr = float(np.percentile(off_all, 90))  # an 'onset' must beat the 90th pct of off-beat flux
B["has_onset"] = B.on > thr

# beat-phase acoustic profiles per block
k = np.interp(t, tb, np.arange(len(tb)))
prof = []
blocks = [USE[i:i + BLOCK_BEATS] for i in range(0, len(USE) - BLOCK_BEATS + 1, BLOCK_BEATS)]
for bl in blocks:
    m = (k >= bl[0]) & (k < bl[-1] + 1)
    ph = ((k[m] % 1) * BINS).astype(int)
    prof.append(np.bincount(ph, onset[m], BINS) / np.bincount(ph, minlength=BINS))
prof = np.array(prof)
mean_prof = prof.mean(0)
r_block = [float(np.corrcoef(p, mean_prof)[0, 1]) for p in prof]
# fraction of block-profile variance that is shared (beat-locked mean) vs block-specific
tot = prof.var(axis=1).mean()
shared = mean_prof.var()

# how separable is 'constant clock' from 'scaled by per-beat accent'? correlation between a
# constant regressor and the accent regressor across beats = 1/sqrt(1 + CV^2)
cv_on = float(B.on.std() / abs(B.on.mean())) if B.on.mean() != 0 else np.nan
acc = B.accent.to_numpy()
corr_const_acc = float(acc.mean() / np.sqrt(np.mean(acc ** 2)))

# runs of beats without an onset
runs, cur = [], []
for _, r in B.iterrows():
    if not r.has_onset:
        cur.append(r)
    elif cur:
        runs.append(cur); cur = []
if cur:
    runs.append(cur)
run_tbl = [dict(start_s=round(r[0].time_s, 2), n_beats=len(r)) for r in runs if len(r) >= 2]

sect = {}
for name, (a, b) in {"intro_0_35": (0, 35), "35_65": (35, 65), "65_125": (65, 125), "125_191": (125, 191)}.items():
    s = B[(B.time_s >= a) & (B.time_s < b)]
    sect[name] = dict(n_beats=int(len(s)), frac_onset=float(s.has_onset.mean()),
                      median_accent=float(s.accent.median()), accent_sd=float(s.accent.std()))

summary = dict(
    n_usable_beats=int(len(B)), first_beat=int(USE[0]), last_beat=int(USE[-1]),
    n_blocks_2bar=len(blocks), onset_threshold_z=thr,
    frac_beats_with_onset=float(B.has_onset.mean()), n_beats_without_onset=int((~B.has_onset).sum()),
    accent_median=float(B.accent.median()), accent_cv=float(acc.std() / abs(acc.mean())),
    corr_constant_vs_accent_regressor=corr_const_acc,
    block_profile_corr_with_mean=dict(median=float(np.median(r_block)), min=float(np.min(r_block))),
    block_profile_shared_var_frac=float(shared / tot),
    runs_without_onset_ge2=run_tbl, by_section=sect,
    downbeat_vs_other_accent=dict(downbeat=float(B[B.beat_in_bar == 1].accent.median()),
                                  others=float(B[B.beat_in_bar != 1].accent.median())),
)
B.to_csv(OUT / "acoustic_levers.csv", index=False)
(OUT / "acoustic_levers.json").write_text(json.dumps(summary, indent=1))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(3, 1, figsize=(14, 9))
ax[0].bar(B.time_s, B.accent, width=0.5, color=np.where(B.has_onset, "C0", "C3"))
ax[0].set(ylabel="on-beat accent (z)", title="Per-beat acoustic accent (red = no onset above threshold)")
ax[1].plot(B.time_s, B.energy)
ax[1].set(ylabel="log energy", xlabel="time (s)")
ph = (np.arange(BINS) + 0.5) / BINS
for p in prof:
    ax[2].plot(ph, p, color="grey", lw=0.5, alpha=0.6)
ax[2].plot(ph, mean_prof, color="k", lw=2)
ax[2].set(xlabel="beat phase", ylabel="onset z", title=f"Beat-phase onset profile, {len(blocks)} two-bar blocks")
fig.tight_layout()
fig.savefig(OUT / "acoustic_levers.png", dpi=110)
print(json.dumps(summary, indent=1))
