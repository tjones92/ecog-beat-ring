# Phase 3 validation: results (2026-12-04)

Run: `validate.py` on SMC (389 ch) and IFG (229 ch). For each region:
- 20 seeds of planted conditions;
- 100 seeds of substrate only.

All tests use the TRF600 residual, alpha 0.0125 in both halves. No real beat-phase averages or coherencies were computed.

## Checks (stated in `validate.py` before the run)

| Check | Requirement | SMC | IFG | Result |
|---|---|---|---|---|
| F1: false positives, 'ring' on none | ≤ 1/100 per test | A 0, B_half 0, B_bar 0, C 0 | all 0 | pass |
| F2: A_jpca on the buried ring (0.075 + line 0.225) | ≥ 14/20 | **10/20** | 16/20 | **FAIL** |
| F2: A_jpca on the line 0.225 | ≤ 1/20 | 0 | 0 | pass |
| F3: B_half on a half-bar ring 0.1 | ≥ 16/20 | 20 | 18 | pass |
| F3: B_bar on a bar ring 0.1 | ≥ 16/20 | 20 | 19 | pass |
| F3: beat ring 0.1 called by B_half / B_bar | ≤ 1/20 | 0 / 0 | 0 / 0 | pass |
| F4: C on a drifting ring 0.3 | ≥ 14/20 | 20 | 17 | pass |
| F4: C on a stationary ring 0.3 | ≥ 14/20 | 20 | 18 | pass |
| F4: C on a line 0.225 / flank oscillation 0.3 | ≤ 1/20 | 0 / 0 | 0 / 0 | pass |
| F5: acoustic leakage (linear 0.2 + adapt 0.2), pooled | ≤ 2/80 per test | — | — | 0/80 for every test: pass |

**Outcome:**
- **Test A is dropped.** The ordinary PCA plane found the buried ring in 20/20 runs in both regions, while jPCA found it in 10/20 (SMC) and 16/20 (IFG).
  - So the feared gap (a ring hidden under a larger line, outside the top-2 plane) doesn't arise for HFA: the frozen PCA test already catches it.
  - The Gámez difference about PC2–PC3 therefore doesn't undercut Phase 2.
- **Tests B (half-bar, bar) and C pass** and can be frozen.

## Detection limits: amplitude for 80% detection as a ring

| Test | SMC | IFG |
|---|---|---|
| B_half (half-bar ring) | ≈ 0.06 | ≈ 0.075 |
| B_bar (bar ring) | ≈ 0.07 | ≈ 0.09 |
| C (drifting ring) | between 0.1 (0/20) and 0.2 (20/20) | ≈ 0.29 |
| C (stationary ring) | between 0.1 and 0.2 | ≈ 0.28 |
| *Phase 2 grid test, stationary beat ring, alpha 0.05 (for reference)* | *0.048* | *0.068* |

**The frozen grid test called the drifting ring a ring in 0/200 runs, even at 0.3 SD.** The gap that motivated test C was real: Phase 2 could not have seen a pulse that drifts like this.

Test C is roughly 3–4× less sensitive than the grid test. That cost comes from real slow HFA activity in the beat band, which has consistent lags of its own.
