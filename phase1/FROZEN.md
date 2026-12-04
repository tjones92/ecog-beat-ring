# Phase 1 rule: FROZEN (2026-12-03)

Frozen before any beat-phase average of the unshuffled Bellier HFA was computed. The SHA-256 of every file the Phase 2 run depends on is in `freeze.json`. `phase2/run_phase2.py` refuses to run if any of them differs.

## Data and units

- **Beat grid:** the user's hand map `wall1.mid` → `phase0/bellier_beatgrid.csv`, with no offset correction.
- **Blocks:** beats 2–313, in 39 blocks of 2 bars (8 beats), with 24 phase bins per beat. The halves are alternating blocks.
- **Channels:** clean channels only (`phase0/bellier_hfa_channels.csv`). Regions are taken from FreeSurfer labels (`core.region_of`).
  - Artifact-masked samples are set to the channel median, then each channel is z-scored.
  - **The flagged spike and drift channels (`flagged_channels.csv`) are kept.** The substrate runs included them, with 0 ring false positives in 300 runs. A re-run without them is descriptive only.

## Rule

This is Project 1's three-way rule (`p1core_project1.py`, SHA-256 matches Project 1's frozen `decision_rule.json`), applied through `core.run_rule`:
- cross-validated PCA plane;
- signed area with 2,000 sign flips;
- decoding against 100 offset draws and 100 Fourier draws (phases per patient and block);
- alpha 0.05 in both halves.

Outcomes are ring, locked or none.

## Pre-specified results

1. **STG population, main rule:** positive control, expected to come out ring or locked.
2. **SMC population, then IFG population: clock ring ⇔ the TRF600 residual comes out "ring"** (primary). Each region is reported on its own, with no multiplicity correction. On substrate the measured false-positive rate is 0/100 per region.
3. **Secondary check, trfx** (`contrasts_ext.py`, TRF600 plus 7 nonlinear features), reported with every SMC and IFG result:
   - a TRF600 ring that is also a trfx ring is labelled *robust to the nonlinear sound model*;
   - otherwise it is labelled *not robust to the nonlinear sound model*.
4. **Main rule in SMC and IFG:** reported as "beat-locked of any origin". It cannot separate clock from sound.
5. **Descriptive only:**
   - per-patient results (patients with ≥ 4 clean channels in the region);
   - population results without the flagged channels.

## Sensitivity (what a null rules out)

The clock-ring amplitude for 80% detection as a ring under TRF600 is:
- SMC 0.048 SD;
- IFG 0.068 SD.

Amplitude is the RMS of the beat-phase loop over the involved channels (25% of the region).

Under a 0.1 SD acoustic wave, TRF600 finds a 0.05 SD clock in 30/40 runs (sweep) and 12/20 (extended-TRF check).

## Known limits, stated before the run

- Leakage of a nonlinear acoustic response as a ring through TRF600 was 0/120 at 0.2 and 0.5 SD. Some rotating leftover gets through at 0.2 SD, and the planted mechanisms are only three.
- The 4/3 lever was rejected in Phase 0.
- With 14 clean medial channels, the SMA clock question can't be tested here.
- Evidence: `SWEEP_RESULTS.md`, `sweep_summary.json`, `nonlinear_*.csv`, `extcheck_*.csv`.
