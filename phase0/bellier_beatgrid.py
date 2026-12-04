"""Phase 0 step 3: beat grid for thewall1.wav from the hand-made MIDI beat map.

Inputs : wall1.mid (user's hand-mapped tempo map; BEAT track note 12 = downbeat,
         13 = other beat; EVENTS track text markers), data/raw/bellier/thewall1.wav
Outputs: phase0/bellier_beatgrid.csv   one row per beat (time, bar, beat-in-bar, local bpm)
         phase0/bellier_beatgrid.json  summary, alignment check, 4/3 test
         phase0/bellier_beatgrid.png   diagnostics
         phase0/thewall1_clicks.wav    song + clicks (high = downbeat) for listening

Tests written before looking at the outputs:
  A. Alignment: the onset envelope, averaged at lags around each beat, should peak
     near lag 0 (|peak| <= 30 ms) if MIDI time 0 == WAV time 0. Report best lag.
  B. 4/3 hypothesis (65-125 s): resample the onset envelope onto beat-phase time
     (16 samples/beat) and take its spectrum in cycles-per-beat. Hypothesis is
     supported if, in 65-125 s, power at 4/3 cyc/beat (dotted-eighth delay period
     0.75 beat) exceeds the local median and is clearly greater than in the
     100-bpm-only sections (35-65 s, 130-190 s); and the hand map stays near
     100 bpm there (i.e. the human tracker did NOT follow 133 bpm).
Run: python -I phase0/bellier_beatgrid.py  (from the project root)
"""
import json
import sys
from pathlib import Path

import mido
import numpy as np
from scipy.io import wavfile
from scipy.signal import stft, resample_poly

ROOT = Path(__file__).resolve().parents[1]
MIDI = ROOT / "wall1.mid"
WAV = ROOT / "data/raw/bellier/thewall1.wav"
OUT = ROOT / "phase0"

# ---------------------------------------------------------------- MIDI beats
mid = mido.MidiFile(MIDI)
tpb = mid.ticks_per_beat
tempo_changes, notes, markers = [], [], []
for track in mid.tracks:
    tick = 0
    for msg in track:
        tick += msg.time
        if msg.type == "set_tempo":
            tempo_changes.append((tick, msg.tempo))
        elif msg.type == "note_on" and msg.velocity > 0:
            notes.append((tick, msg.note))
        elif msg.type == "text":
            markers.append((tick, msg.text))
tempo_changes.sort()


def tick_to_sec(target):
    elapsed, prev, tempo = 0.0, 0, 500000
    for tk, tp in tempo_changes:
        if tk > target:
            break
        elapsed += mido.tick2second(tk - prev, tpb, tempo)
        prev, tempo = tk, tp
    return elapsed + mido.tick2second(target - prev, tpb, tempo)


notes.sort()
note_ticks = np.array([n[0] for n in notes])
assert np.all(note_ticks % tpb == 0), "beat notes not on quarter-note ticks"
beat_idx = note_ticks // tpb
assert np.array_equal(beat_idx, np.arange(len(beat_idx))), "beat notes not contiguous"
is_down = np.array([n[1] == 12 for n in notes])
t_beat = np.array([tick_to_sec(t) for t in note_ticks])
marker_sec = {txt: tick_to_sec(tk) for tk, txt in markers}
marker_beat = {txt: tk / tpb for tk, txt in markers}

bar = np.cumsum(is_down)  # bar 1 = first downbeat
beat_in_bar = np.zeros(len(t_beat), int)
for i in range(len(t_beat)):
    beat_in_bar[i] = 1 if is_down[i] else beat_in_bar[i - 1] + 1
ibi = np.diff(t_beat)
local_bpm = np.r_[60 / ibi, np.nan]

sr, x = wavfile.read(WAV)
x = x.astype(np.float64)
if x.ndim > 1:
    x = x.mean(1)
x /= np.abs(x).max()
dur = len(x) / sr

# ---------------------------------------------------------------- onset envelope
# Spectral flux on log-magnitude STFT, 100 Hz frame rate (matches HFA rate).
hop = sr // 100 if sr % 100 == 0 else int(round(sr / 100))
f, tt, Z = stft(x, sr, nperseg=2048, noverlap=2048 - hop, boundary=None, padded=False)
S = np.log1p(100 * np.abs(Z))
flux = np.maximum(np.diff(S, axis=1), 0).sum(0)
t_env = tt[1:]  # flux between frames k-1 and k -> time of frame k (window centre)
env = (flux - flux.mean()) / flux.std()
fs_env = 1 / np.median(np.diff(t_env))
del Z, S

# ---------------------------------------------------------------- Test A: alignment
music = (t_beat >= marker_sec["[music_start]"]) & (t_beat <= marker_sec["[music_end]"])
lags = np.arange(-0.25, 0.2501, 0.005)
prof = np.array([np.interp(t_beat[music] + L, t_env, env).mean() for L in lags])
best_lag = float(lags[np.argmax(prof)])
# per-section alignment (5 bars per window) to catch drift
sec_lag = []
for b0 in range(1, bar.max() + 1, 8):
    m = music & (bar >= b0) & (bar < b0 + 8)
    if m.sum() < 8:
        continue
    p = np.array([np.interp(t_beat[m] + L, t_env, env).mean() for L in lags])
    sec_lag.append((float(t_beat[m][0]), float(lags[np.argmax(p)]), float(p.max())))

# ---------------------------------------------------------------- Test B: 4/3
SPB = 16  # samples per beat in beat-phase time
phase_grid = np.arange(0, len(t_beat) - 1, 1 / SPB)
t_of_phase = np.interp(phase_grid, np.arange(len(t_beat)), t_beat)
env_phase = np.interp(t_of_phase, t_env, env)


def beat_spectrum(t0, t1):
    m = (t_of_phase >= t0) & (t_of_phase < t1)
    y = env_phase[m] - env_phase[m].mean()
    n = len(y)
    Y = np.abs(np.fft.rfft(y * np.hanning(n), n=8 * n)) ** 2
    fr = np.fft.rfftfreq(8 * n, d=1 / SPB)  # cycles per beat
    return fr, Y / Y.sum()


def band_power(fr, P, f0, hw=0.04):
    return float(P[(fr > f0 - hw) & (fr < f0 + hw)].max())


sections = {"A_35_65": (35, 65), "B_65_125": (65, 125), "C_130_190": (130, 190)}
spec = {}
for name, (a, b) in sections.items():
    fr, P = beat_spectrum(a, b)
    ref = float(np.median(P[(fr > 0.2) & (fr < 4.5)]))
    spec[name] = {
        "f": fr, "P": P,
        "bpm_hand_median": float(np.nanmedian(local_bpm[(t_beat >= a) & (t_beat < b)])),
        **{f"p_{k}": band_power(fr, P, v) / ref for k, v in
           {"1": 1.0, "4_3": 4 / 3, "2": 2.0, "8_3": 8 / 3, "4": 4.0, "3_4": 0.75}.items()},
    }

# raw-time (not beat-warped) acoustic periodicity in 65-125 s for reference
m = (t_env >= 65) & (t_env < 125)
y = env[m] - env[m].mean()
ac = np.correlate(y, y, "full")[len(y) - 1:]
ac /= ac[0]
lag_s = np.arange(len(ac)) / fs_env
win = (lag_s > 0.3) & (lag_s < 1.0)
ac_peak_s = float(lag_s[win][np.argmax(ac[win])])

# ---------------------------------------------------------------- outputs
import pandas as pd  # noqa: E402

df = pd.DataFrame({
    "beat": np.arange(len(t_beat)), "time_s": t_beat.round(5), "bar": bar,
    "beat_in_bar": beat_in_bar, "downbeat": is_down.astype(int),
    "local_bpm": np.round(local_bpm, 3),
    "in_music": music.astype(int),
})
df.to_csv(OUT / "bellier_beatgrid.csv", index=False)

summary = {
    "midi": {"file": MIDI.name, "ticks_per_beat": tpb, "n_beats": int(len(t_beat)),
             "n_downbeats": int(is_down.sum()), "n_tempo_events": len(tempo_changes),
             "time_signatures": [f"{m.numerator}/{m.denominator}" for m in mid.tracks[0]
                                 if m.type == "time_signature"],
             "markers_sec": marker_sec, "markers_beat": marker_beat,
             "first_beat_s": float(t_beat[0]), "last_beat_s": float(t_beat[-1]),
             "wav_duration_s": dur, "bars_not_4_beats": [int(b) for b in np.unique(bar)
                                                         if (bar == b).sum() != 4]},
    "tempo": {"bpm_median_music": float(np.nanmedian(local_bpm[music])),
              "bpm_min_music": float(np.nanmin(local_bpm[music][:-1])),
              "bpm_max_music": float(np.nanmax(local_bpm[music][:-1])),
              "ibi_cv_music": float(np.std(ibi[music[:-1]]) / np.mean(ibi[music[:-1]]))},
    "testA_alignment": {"onset_env": "log-spectral flux, 100 Hz",
                        "best_lag_s": best_lag, "peak_z": float(prof.max()),
                        "z_at_0": float(prof[np.argmin(np.abs(lags))]),
                        "pass_|lag|<=0.03": abs(best_lag) <= 0.03,
                        "per_8bar_window": [{"t0": a, "best_lag_s": b, "peak_z": c}
                                            for a, b, c in sec_lag]},
    "testB_four_thirds": {
        "power_rel_to_median": {k: {kk: vv for kk, vv in v.items() if kk not in ("f", "P")}
                                for k, v in spec.items()},
        "raw_autocorr_peak_65_125_s": ac_peak_s,
        "raw_autocorr_peak_bpm": 60 / ac_peak_s,
    },
}
(OUT / "bellier_beatgrid.json").write_text(json.dumps(summary, indent=2))

# ---------------------------------------------------------------- figure
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

fig, ax = plt.subplots(2, 2, figsize=(13, 8))
ax[0, 0].plot(t_beat[:-1], local_bpm[:-1], ".-", ms=3)
for txt, s in marker_sec.items():
    ax[0, 0].axvline(s, color="k", ls=":", lw=0.8)
for s in (65, 125):
    ax[0, 0].axvspan(65, 125, color="orange", alpha=0.08)
ax[0, 0].set(xlabel="time (s)", ylabel="hand-map bpm", title="Hand-mapped local tempo")
ax[0, 1].plot(lags * 1000, prof)
ax[0, 1].axvline(0, color="k", lw=0.8)
ax[0, 1].set(xlabel="lag after beat (ms)", ylabel="mean onset z",
             title=f"Test A: onset strength around beats (best {best_lag*1000:.0f} ms)")
for name, v in spec.items():
    ax[1, 0].plot(v["f"], v["P"], label=f"{name} (hand {v['bpm_hand_median']:.1f} bpm)", lw=1)
for f0 in (0.75, 1, 4 / 3, 2, 8 / 3, 4):
    ax[1, 0].axvline(f0, color="k", ls=":", lw=0.6)
ax[1, 0].set(xlim=(0.2, 4.5), xlabel="cycles per beat", ylabel="norm. power",
             title="Test B: beat-warped onset spectrum (dotted lines 3/4,1,4/3,2,8/3,4)")
ax[1, 0].legend(fontsize=8)
ax[1, 1].plot([s[0] for s in sec_lag], [s[1] * 1000 for s in sec_lag], "o-")
ax[1, 1].axhline(0, color="k", lw=0.8)
ax[1, 1].set(xlabel="window start (s)", ylabel="best lag (ms)",
             title="Alignment by 8-bar window (drift check)")
fig.tight_layout()
fig.savefig(OUT / "bellier_beatgrid.png", dpi=120)

# ---------------------------------------------------------------- click track
clicks = np.zeros_like(x)
n_click = int(0.03 * sr)
tc = np.arange(n_click) / sr
for t, d in zip(t_beat, is_down):
    f0 = 1760 if d else 880
    c = np.sin(2 * np.pi * f0 * tc) * np.exp(-tc / 0.008)
    i0 = int(round(t * sr))
    if i0 >= len(x):
        continue
    seg = clicks[i0:i0 + n_click]
    seg += c[: len(seg)] * (0.6 if d else 0.4)
mix = 0.6 * x + clicks
mix /= np.abs(mix).max()
wavfile.write(OUT / "thewall1_clicks.wav", sr, (mix * 32767).astype(np.int16))

print(json.dumps({k: v for k, v in summary.items() if k != "testA_alignment"}, indent=1))
print("alignment:", {k: v for k, v in summary["testA_alignment"].items() if k != "per_8bar_window"})
