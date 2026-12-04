# Phase 3 rule: FROZEN (2026-12-04)

The user approved the freeze after the blind validation (`VALIDATION_RESULTS.md`).
- No Phase 3 statistic had been computed on unshuffled data before the freeze.
- Phase 2 (null) had already been run. Phase 3 consists of new tests and cannot change Phase 2's verdict.
- Hashes are in `freeze.json`. `run_phase3.py` refuses to run if any of them differs.

## Tests

**Test A (jPCA) was dropped** because it failed check F2. Plain PCA, as already frozen, found the buried ring in 20/20 runs in both regions.

**Primary family:** SMC and IFG, each on the TRF600 residual. Alpha is 0.0125 in both halves (validated at this value, which was set for 4 tests; it is kept as is with 3).
- **B_half:** a 2-beat cycle with 24 bins, odd harmonics only (the beat-level part removed). PCA plane; the frozen three-way rule; 200 offset and 200 Fourier draws; 2000 sign flips.
- **B_bar:** a 4-beat cycle, odd harmonics only (the half-bar and beat parts removed). Otherwise as B_half.
- **C:** a grid-free test using held-out imaginary coherency in the 1.40–1.95 Hz band. For each patient with ≥ 4 channels, the rotation plane is the leading singular pair from the training half, and the per-block held-out terms are summed over patients.
  - Sign-flip p ≤ 0.0125 in both halves.
  - The beat band must also exceed the mean of the flanking bands (1.00–1.30 and 2.20–2.80 Hz), with the same sign-flip test at the same alpha.
  - Outcomes: ring, beatband_only or none.

**A claim needs outcome "ring"** in a region and test. Each is reported on its own.
- **Secondary label:** the same test on the trfx residual. The result reads "robust to nonlinear sound model" if trfx also gives a ring, and "not robust" otherwise.

**Positive control:** STG on the unmodified signal, all three tests. STG on the TRF600 residual is reported as well.

**Descriptive:**
- C on the unmodified SMC and IFG signal.
- For C, how tightly each patient's rotation phase follows the song's beat grid (PLV), over the whole song and within blocks.
  - A steady ring in simulation gives about 0.62 / 0.76. A drifting ring gives about 0.07 / 0.57.

## Detection limits (80% found as a ring, TRF600 residual)

| Test | SMC | IFG |
|---|---|---|
| B_half | ≈ 0.06 SD | ≈ 0.075 SD |
| B_bar | ≈ 0.07 SD | ≈ 0.09 SD |
| C, drifting ring | 0.1–0.2 SD | ≈ 0.29 SD |

## Known limits, stated before the run

- A positive C result shows a rotating oscillator at the beat rate. It does not show entrainment to the music: there is no listening-free baseline, and the flanking-band contrast is only a partial control.
- C is 3–4× less sensitive than the grid test.
- Spike and drift channels are kept, as in Phase 2.
