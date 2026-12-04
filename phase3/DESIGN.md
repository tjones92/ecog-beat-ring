# Phase 3 design: three new tests motivated by Gámez et al. (2019) and individual entrainment (DRAFT, 2026-12-03)

Status: **draft, not frozen.** These are new pre-registered tests. They follow a frozen Phase 2 that came out null (no clock ring in SMC or IFG). They are not a re-analysis of Phase 2 and can't change its verdict. Same discipline as before: plan, plant, set the rule blind, freeze, run.

**What has and hasn't been seen.**
- Phase 2 computed beat-level beat-phase averages for SMC, IFG and STG (`phase2/loops_*.npz`). Only the rule's summary numbers were read from them; nothing was plotted.
- Test A re-uses those averages with a different plane. It is therefore partly informed: we know the top-2-PC plane shows nothing.
- Tests B and C use quantities that have never been computed on unshuffled data.

## Why these three tests

Phase 2 can miss a real clock in three ways:

| Gap | Where it comes from | Test |
|---|---|---|
| The ring sits under a larger non-rotating component, not in the top 2 PCs | Gámez's circle was in PC2–PC3, and they used 8 dimensions. Our plane is the top 2 PCs, and decoding happens in that plane too. | **A** |
| The pulse is felt at another level of the meter (half-bar, bar) | The beat-phase average cancels a 2-beat cycle and can't see a bar-level loop | **B** |
| The internal pulse drifts against the song, so its phase relative to the beat is not stable | Gámez aligned cycles to each monkey's own taps. We used the song's grid, and we have no taps. | **C** |

A fourth idea, fitting each patient's own grid (tempo drift and phase slips), is **deferred**. It is the easiest one to fool ourselves with, and is worth doing only if C finds something.

## Shared setup (unchanged from the freeze)

- Bellier HFA, clean channels, regions as in Phase 1.
- Artifact handling and z-scoring as before.
- Substrate: each patient's blocks reversed or shifted.
- 2-bar blocks (beats 2–313, 39 blocks); halves = alternating blocks.
- Clock vs sound: **TRF600 residual is the primary input** for SMC and IFG; trfx is a reported secondary check. STG on the unmodified signal is the positive control.
- Code: new modules in `phase3/`. Frozen files are imported, never edited.

## Test A: rotation plane found among the top 6 PCs (jPCA)

- **Method.** Project 1's own `plane_jpca` (verbatim, already in the hashed `p1core_project1.py`):
  - fit within the top 6 PCs of the training half's beat-phase average;
  - choose the rotation plane whose rate is closest to one cycle per beat.
- Everything else is the frozen three-way rule (held-out area with sign flips, decoding against offset and Fourier nulls), with `fit="jpca"`.
- `core.run_rule` hard-codes `"pca"`, so Phase 3 gets a copy with a fit argument. It calls the same `evaluate`.
- **Known from Project 1:** jPCA was less sensitive than PCA when the ring *is* the top plane (it never reached 80% on the medial ring in 8 of 12 cases). It's included only for the buried-ring case. The plants below measure what it gains and loses here.
- **New plant, "buried ring":** a clock ring at amplitude a, plus a clock line at 2a and at 3a on an overlapping set of channels. The line dominates PC1.
  - PCA should miss or dilute the ring; jPCA should find it.
  - Line-only plants at the same amplitudes must not be called a ring.

## Test B: half-bar and bar cycles

- The cycle becomes 2 beats (half-bar) or 4 beats (bar), with 24 bins per cycle.
- The block stays 8 beats, which gives 4 half-bar cycles or 2 bar cycles per block.
- Beat 2 is beat 3 of bar 1, and the song is 4/4 throughout. The bar cycle therefore starts on beat 3 of each bar, in the same place in every block. Ring tests don't depend on where the phase origin is.
- Measures, nulls and rule are the same; PCA plane (as frozen).
- Plants:
  - a clock ring at 1 cycle per half-bar and per bar;
  - the matching line;
  - the acoustic wave.
  - The **beat-level clock** is also planted, to check it isn't misread as a bar-level ring.
- Caveat: with only 2 bar cycles per block, the bar-level test is noisier. Its 80% detection amplitude will be measured, not assumed.

## Test C: rotation at the beat rate without the beat grid (within each patient)

**Idea.** A ring is a set of channels that keep consistent timing *differences* among themselves at the beat rate. Those differences can be measured without reference to the song, so a pulse that drifts against the music still counts.

**Statistic: held-out imaginary coherency.**
1. Band-pass the TRF600 residual at the beat rate, 1.40–1.95 Hz. On the analysed beats the grid's local tempo runs 83–114 bpm (1.38–1.89 Hz), with 90% of beats at 95–102 bpm (1.59–1.70 Hz); the median is 99.5 bpm (1.66 Hz).
2. Per patient, per block: the complex cross-spectrum across the patient's channels in the region, then coherency.
3. The imaginary part is antisymmetric. Zero-lag spread (volume conduction, or a shared line-like response) contributes nothing to it, so it measures consistent non-zero lags, which is what a rotation needs.
4. Fit on one half's blocks: the leading singular pair (u, v) of the mean imaginary coherency, i.e. the rotation plane.
5. Held-out term per block b of the other half: `t_b = uᵀ Im(C_b) v`.
6. **Population:** sum t_b over patients with ≥ 4 channels in the region. Each patient's plane is fitted separately, because phases need not align across patients.
7. **Test:** sign flips of the block terms (as the area test does), p ≤ alpha in both halves.

**Band specificity (part of the claim).** The same statistic in two flanking bands, 1.00–1.30 Hz and 2.20–2.80 Hz. These avoid half and double the beat rate (0.83 and 3.3 Hz).
- A beat-rate claim needs the beat band to pass, and its held-out term to exceed the mean of the flanking bands, tested by sign flips of the per-block difference.

**Descriptive, once a ring is found:**
- how tightly the rotation's phase follows the song's beat: phase-locking to the grid, overall and per block;
- how it drifts.

The signature of a personal pulse that drifts would be a ring present with weak locking to the song.

**Plants:**

| Plant | Must be |
|---|---|
| Drifting clock ring: beat-rate ring whose phase relative to the song random-walks, independently per patient (phase diffusion set so locking to the grid is about 0.5 within a block and about 0 over the whole song) | detected by C. The frozen grid test should mostly miss it (reported, to show the gap was real). |
| Stationary clock ring (as in Phase 1) | detected by C |
| Clock line (zero lag) | not a ring |
| Acoustic wave, linear and nonlinear (after TRF600) | not a ring |
| Intrinsic oscillation in a flanking band (1.15 Hz ring) | fails band specificity |
| None | nothing (false-positive rate) |

**Known weakness, stated now.** The brain has intrinsic slow rhythms near 1.6 Hz, and Bellier has no listening-free baseline. A C-positive result would show "a rotating oscillator at the beat rate". It would not show "entrained to the music". The flanking-band contrast is the only partial control. The write-up will say so.

## Decision rules (to be finalized at the freeze)

- **Family:** SMC and IFG × {A, B half-bar, B bar, C} = 8 primary tests. STG positive controls are reported separately.
- **Proposed:** Bonferroni within each region, alpha = 0.05/4 = 0.0125 per test in both halves.
  - The offset and Fourier nulls go up to 200 draws so the smallest attainable p (0.005) is below that alpha.
  - Detection amplitudes are calibrated at this alpha on substrate.
- **Alternative:** keep alpha 0.05 and report the family-wise false-positive rate measured on substrate. That needs more null seeds to pin it down.
- **Freeze checks (stated as pass/fail before the sweep):**
  - substrate false positives ≤ 1/100 per test per region;
  - buried ring found by A where PCA fails;
  - drifting clock found by C where the frozen grid test fails;
  - acoustic plants leak as a ring in ≤ 5%.
  - If any check fails, that test is dropped or redesigned before freezing, not patched after.

## Compute (rough)

- A: about 2 h (SMC, IFG, STG; 20 seeds; buried-ring and line plants, plus re-use of the Phase 1 conditions).
- B: about 3 h (two cycle levels).
- C: about 1–2 h (FFT-based and cheap; the TRF residual dominates).
- Run sequentially, one region at a time. **About 6–8 h, overnight.** Phase 3 on real data afterwards: under 1 h.

## Open decisions for the user

1. Multiplicity: Bonferroni at 0.0125 per test (proposed), or alpha 0.05 with the measured family-wise rate.
2. Drift strength for the drifting-clock plant: is "locking about 0.5 within 2 bars, about 0 over the song" a plausible model of a passive listener's internal pulse?
3. Whether test C also runs on the unmodified signal as a descriptive comparison (it would include acoustic rotation).

## Validation run (started 2026-12-04)

- Approved by the user as drafted: alpha 0.0125 per test, and the drift strength. The drift computes to 2.3 rad²/s, which gives a resultant length of 0.5 within 4.8 s.
- Code: `p3core.py`, `validate.py`. The pass/fail checks F1–F5 are in the `validate.py` docstring.
- **Amendment before the full run** (based on a 1-seed smoke run on SMC substrate; no real data involved): test C found nothing at 0.1 SD, even for a stationary ring.
  - Cause: real slow HFA in the 1.4–1.95 Hz band has consistent within-patient lags of its own, which swamp a small ring. In white noise, C detected 0.1 SD rings 5/5.
  - C's plants now also run at 0.2 and 0.3 SD, and check F4 is stated at 0.3.
- The smoke run also hinted that jPCA misses the buried ring while PCA finds it (one seed). Check F2 decides.
