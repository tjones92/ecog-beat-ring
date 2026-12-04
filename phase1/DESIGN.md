# Phase 1 design: rule chosen blind on planted signals (DRAFT, 2026-12-01)

Status: **draft, not frozen.** No beat-phase average of the unshuffled HFA has been computed. Nothing in Phase 1 may compute one.

## 1. Units of analysis

**Blocks.** The usable beats are 2–313 (312 beats). They are cut into 39 contiguous **2-bar blocks** of 8 beats each. Phase 0 fixed 2 bars as the minimum block length, because the 95th percentile of HFA autocorrelation reach is 2.3 s and a bar lasts 2.4 s. Blocks play the role that trials played in Project 1:
- each block gives a beat-phase average with 24 bins per beat, averaged over its 8 beats;
- the sign-flip test flips per-block influence terms;
- the halves interleave by **alternating blocks** (odd/even), so each half covers every section of the song.

Adjacent blocks touch. Autocorrelation at 1 bar is about 0.01 (median), so with 2-bar blocks the dependence between neighbours is small. Phase 1 will check the false-positive rate on substrate. If it is inflated, the fallback is to drop every other boundary beat, or to use 4-bar blocks.

**Electrodes and regions.** Clean channels only (2,395), with regions taken from FreeSurfer labels as in Phase 0:
- STG: superior and transverse temporal;
- SMC: pre- and postcentral;
- IFG: pars opercularis, triangularis and orbitalis.

Each region is analysed at two levels:
- **per patient**, when the patient has ≥ 4 clean channels in the region;
- as a **population**: all patients' channels in the region stacked on the shared song timeline. This is valid because everyone heard the same stimulus at the same times, and blocks are identical across patients.

The population is the primary test. Per-patient results are descriptive.

## 2. Measures (carried over from Project 1, `phase1_core.py`)

- Cross-validated PCA plane: fit on one half's block-average beat-phase loop, measure on the other half, then swap.
- **Area:** held-out signed area, as a leave-one-out U-statistic over held-out blocks, tested by sign flips of per-block influence terms. This is the direction test. A line, or unlocked intrinsic rotation, has expected area 0.
- **Decoding:** held-out beat-phase decoding, tested against an offset null (each block's bins rotated by a random amount) and a Fourier null (each block phase-randomized, with the same phases on every channel of a patient).
- The three-way outcome is as in Project 1: ring present / beat-locked but no ring / nothing beat-locked.

## 3. Substrate (noise with real-data properties)

The real HFA, with each patient's blocks independently time-reversed (p = ½) and circularly shifted:
- the same shift is applied to all channels of a patient, which keeps that patient's covariance;
- shifts are independent across patients and blocks.

Any real beat-locked activity ends up at a random phase and direction in every block. The artifact-masked samples are set to the channel median, both before shuffling and in the real run.

## 4. Planted signals

Amplitudes are in units of each channel's SD (about 0.22 robust-scaled units). Signals are planted into a region's channels in every patient.

| Planted signal | Construction | Must be called |
|---|---|---|
| **Clock ring** | Beat-phase sinusoid at one cycle per beat; each channel has a random preferred phase and gain. Its amplitude is **constant on every beat**, whatever the sound. | Ring; survives acoustic control |
| **Clock line** | Same, but every channel shares one phase (gains vary in sign) | Beat-locked, no ring |
| **Acoustic travelling wave** | The stim32 onset envelope convolved with per-channel response kernels at different latencies (50–250 ms). It truly rotates, and it **scales with each beat's acoustics**. | Ring (positive control, STG-like); **must not survive** acoustic control |
| **Acoustic + clock** | Sum of the two at different ratios | Clock part detected |
| **No plant** | Substrate only | Nothing (false-positive rate) |

The 4/3 acoustic-rate ring was dropped along with the 4/3 hypothesis.

## 5. Clock vs sound (to choose among on planted data)

The core problem: any beat-locked response can be linearly predicted from a beat-periodic stimulus at some lag. So an acoustic model with long lags can absorb a clock. They can be separated only through beat-to-beat acoustic variation.

- The audio measure (`acoustic_levers.py`) shows on-beat accent CV 0.71.
- 47 of 312 beats (15%) have no on-beat onset.
- A constant regressor and an accent-scaled regressor correlate at 0.81.

Three candidate contrasts. Phase 1 picks the one with the best clock detection at a fixed false-"clock" rate on the planted acoustic wave:
1. **Encoding-model residual.** Fit a ridge TRF on training blocks from the stim32 bands plus onset envelope, with lags 0 to L. Apply the ring test to held-out residuals. Candidates are L = 300 ms (about ½ beat) and 600 ms (about 1 beat). Ridge is chosen by nested cross-validation within the training blocks. Risk: a long L absorbs the clock. The planted data measure how much.
2. **Accent split.** Compare loop area on low-accent beats with high-accent beats (median split). A clock's area is invariant; an acoustic loop's area scales with accent. Test the area ratio against what the acoustic model predicts.
3. **Constant-vs-scaled regression.** For each channel, regress beat-phase responses on a constant (clock) term plus an accent-scaled term. Run the ring test on the constant term's loop.

## 6. Pre-specified contrasts for Phase 2 (draft)

1. **STG population ring** is the positive control and is expected to pass.
2. **Main test:** an SMC population ring, then an IFG one, that passes the rule *and* survives the chosen clock-vs-sound contrast.
3. Per-patient results and a population summary.

The handoff noted that the SMA/medial clock question can't be answered here: only 14 clean medial channels.

## 7. Open decisions (for the user at the checkpoint)

- Whether a 2-bar block or a 4-bar block is the resampling unit, if the false-positive check passes with both.
- Which clock-vs-sound contrast to use (§5).
- What to do with the 29 channels that have unmasked spikes above 10 and the 7 slowly drifting channels: keep them, clip them, or exclude them. Decided on substrate false positives and sensitivity.
