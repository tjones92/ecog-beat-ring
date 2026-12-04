# Project 3 viability: ds006910, event-locked rotation (EXPLORATORY)

Patients examined here form a **discovery set** and are excluded from any later confirmatory test.

## sub-075 (2026-12-04, `viability.py`, data already on disk from Phase 0)

- 95 trials. Good/good bipolar pairs:
  - 24 precentral;
  - 4 STG;
  - **0 SMA** (no good/good SMA pair, as Phase 0 found).
- 70–110 Hz log power. The baseline is pre-stimulus.
- Project 1's `evaluate` is applied to trial-averaged paths, with halves = trial parity.

| Window | Channels | Time-locked (decoding vs offset null) | Held-out area p (halves) | Axis ratio |
|---|---|---|---|---|
| Precentral, −0.6 to +0.4 s around response onset | 24 | yes (p 0.005, 0.005) | 0.53, 0.35 | 0.24–0.30 (line-like) |
| Precentral, −0.8 to 0 s (pre-speech only) | 24 | yes (0.005, 0.005) | 0.71, 0.97 | 0.51–0.54 |
| STG, −0.1 to +0.9 s around stimulus onset | 4 | yes (0.005, 0.005) | 0.071, 0.054 | 0.23 |
| STG, −0.6 to +0.4 s around response onset | 4 | yes (0.005, 0.005) | **0.0095, 0.0075** | 0.19–0.21 |

**Reading:**
- The machinery works on these data. Strong event-locked trajectories are held-out decodable everywhere.
- Precentral activity around speaking is a **consistent but nearly one-dimensional ramp, not a rotation**.
- Auditory cortex during the patient's own speech traces a consistent curved path, with area p < 0.01 in both halves (4 channels).

**Caveats:**
- **An event-locked "rotation" is geometrically just channels peaking at different latencies.** An out-and-back excursion that curves has signed area. That makes it a much easier target than a beat-periodic ring, so it is a weaker positive control. A confirmatory version would need a null for "rotation beyond what the channels' latency spread implies", e.g. tensor maximum entropy (Elsayed & Cunningham 2017), or a pre-registered comparison.
- The ±0.4 s windows include speaking. Phase 0's EMG screen passed for this patient (no pair above +3 dB at 200–300 Hz), but that has to be repeated per patient.
- Single patient, no SMA.

**Fix during this look:** the first run low-pass filtered the power before taking the log. The filter undershoots below zero, so the log produced spikes and the paths came out as noise. The code now takes 10 ms bin means first, then the log, then the low-pass.

## Next (pending the user's go-ahead for downloads)

- sub-091 or sub-103: each about 288 MB, with 11 good SMA contacts and 15–17 precentral.
- Check their electrode sidecars for good/good SMA pairs before downloading the EDFs.

## sub-091 and sub-103 (2026-12-04)

**Data.** OpenNeuro S3, 8 EDFs, about 576 MB. All files match their dataset keys on size and SHA-256 (the keys are SHA256E, not MD5). Pairs were checked from EDF headers fetched by HTTP range request before the full download.

**EMG screen** (Phase 0 audit script):
- No pair in precentral, SMA or STG exceeds +3 dB at 200–300 Hz.
- One sub-091 pair in "other" does: A25-A26, +3.25 dB.

| Patient | Window | Channels | Time-locked (p, halves) | Area p (halves) | Axis ratio |
|---|---|---|---|---|---|
| sub-091 (98 trials) | precentral+SMA, response | 45 | 0.005, 0.005 | **0.002, 0.002** | 0.37–0.40 |
| | precentral+SMA, pre-speech | 45 | 0.005, 0.005 | 0.045, 0.044 | 0.40–0.44 |
| | SMA only, response | 13 | 0.005, 0.005 | 0.16, 0.036 | 0.55–0.58 |
| | SMA only, pre-speech | 13 | 0.01, 0.005 | 0.18, 0.72 | 0.24–0.34 |
| | STG, stimulus | 7 | 0.005, 0.005 | **0.0055, 0.0005** | 0.55–0.60 |
| | STG, response | 7 | 0.005, 0.005 | 0.11, 0.95 | 0.33 |
| sub-103 (99 trials) | precentral+SMA, response | 36 | 0.005, 0.005 | 0.35, 0.67 | 0.27–0.33 |
| | precentral+SMA, pre-speech | 36 | 0.005, 0.005 | 0.022, 0.59 | 0.40–0.48 |
| | SMA only, response | 8 | 0.36, 0.20 | 0.53, 0.38 | — |
| | SMA only, pre-speech | 8 | 0.27, 0.085 | 0.53, 0.88 | — |
| | STG, stimulus | 10 | 0.005, 0.005 | 1.0, 0.0025 | 0.23–0.27 |
| | STG, response | 10 | 0.005, 0.005 | **0.0005, 0.0005** | 0.20–0.26 |

**Reading.**
- Event-locked population trajectories are easy to find:
  - precentral in 3/3 patients;
  - SMA in 1 of 2;
  - STG in 3/3.
- **The area statistic, though, is not a rotation test for event-locked paths.** `evaluate()` was built for periodic loops, so it closes every path with a chord from its end back to its start. A curved sweep that never returns (sub-091 motor: starts right, sweeps down, ends upper left) therefore gets a large, consistent "area".
- The significant areas here are curved sweeps, not loops, and they can't be called rotation.

**What a real test needs:**
- a rotation measure for open trajectories, e.g.:
  - jPCA rotational R² against a tensor-maximum-entropy null (Elsayed & Cunningham 2017);
  - or consistency of angular velocity within a plane, without closure;
- windows that start and end near baseline;
- planted sweeps vs planted rotations, to validate it blind, as in Projects 1 and 2.
