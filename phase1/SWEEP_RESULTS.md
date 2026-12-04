# Phase 1 sweep: results (2026-12-02)

Run: `sweep.py` on SMC (389 ch), IFG (229 ch), STG (426 ch). For each region:
- 20 seeds × 14 planted conditions;
- 100 substrate-only seeds (seeds 0–19 plus 80 extra).

Every condition was analysed four ways: the main rule, TRF residuals at 300 ms and 600 ms lags, and the constant-term regression. Summary: `sweep_summary.py` → `sweep_summary.{json,csv,png}`. No beat-phase average of unshuffled HFA was computed.

Amplitude is the RMS of the planted beat-phase loop, in channel-SD units, over the involved channels (25% of the region).

## False positives (substrate only, 100 seeds per region)

| Analysis | Called ring | Called beat-locked or ring |
|---|---|---|
| main | 0/100 in all regions | SMC 1, IFG 1, STG 4 /100 |
| trf300, trf600 | 0/100 | 0/100 |
| const | 0/100 | SMC 1, IFG 2, STG 0 /100 |

The 2-bar blocks show no inflation: no ring false positives in 300 substrate runs. **The fallback to 4-bar blocks isn't needed.**

## Clock ring: amplitude for 80% detection as a ring

| Region | main | trf300 | trf600 | const |
|---|---|---|---|---|
| SMC | 0.045 | 0.047 | 0.048 | not reached by 0.1 (75% at 0.1) |
| IFG | 0.049 | 0.068 | 0.068 | not reached (25% at 0.1) |
| STG | 0.046 | 0.065 | 0.067 | not reached (55% at 0.1) |

## Acoustic travelling wave (rotates; must not survive the contrast)

| Analysis | Called ring, 0.05 / 0.1 / 0.2 SD (pooled over regions) |
|---|---|
| main | 12/60 · 60/60 · 60/60 (expected: it is a real rotation) |
| trf300, trf600 | **0/60 · 0/60 · 0/60** in every region (95% upper bound 4.9% per region) |
| const | 0/60 · 0/60 · 4/60 |

## Acoustic 0.1 + clock ring 0.05 (clock must be found)

| Region | main | trf300 | trf600 | const |
|---|---|---|---|---|
| SMC | 19/20 | 9/20 | **17/20** | 1/20 |
| IFG | 18/20 | 4/20 | **13/20** | 0/20 |
| STG | 20/20 | 3/20 | **15/20** | 0/20 |

With 300 ms lags, the planted acoustic kernels (latency 50–250 ms, Gaussian SD 40 ms) are only partly modelled, and the leftover interferes with the clock. The 600 ms lags cover the whole response.

## Clock line (must not be called a ring)

- **main:** 8/180 runs called a ring (SMC 2/60, IFG 1/60, STG 5/60). That is above Project 1's 0/60.
- **TRF:** 0/180.
- **const:** 3/180.

## Reading

- **Constant-term regression: rejected.** At 0.1 SD it still misses the clock 25–75% of the time, it lets 4/60 strong acoustic waves through, and it finds the clock in the mixture in 1/60 runs.
- **TRF600 over TRF300.** They tie on the clock alone and on removing the acoustic wave, but TRF600 finds the clock under an acoustic wave 3–4× more often.
- **The feared absorption of a clock by a one-beat-long TRF is small:** in SMC it costs nothing, and in IFG and STG about 40%.
- **The main rule's 4% line-as-ring rate is new.**
  - It doesn't affect the TRF600 test.
  - It does weaken a "ring" result from the main rule alone, which here is only the STG positive control.
  - Cause not yet diagnosed. A possible one is the substrate's shuffled real acoustic rotations interacting with a strong locked axis.

## Nonlinear acoustic leakage check (2026-12-02, `nonlinear_check.py`)

Setup: three kinds of planted response, all at 0.2 SD, 10 seeds each, in SMC and IFG.
- **adapt:** divisive adaptation;
- **spectral:** band-tuned flux;
- **saturate:** tanh compression.

| | main rule: ring | TRF600: ring | TRF600: locked |
|---|---|---|---|
| Pooled (60 runs) | 59/60 | **0/60** | 1/60 (IFG saturate) |

**By the reading rule set beforehand, it passes:** leakage as a ring is below 5% (95% bound). No kind reached 3/10.

**But leftover rotation does get through (post hoc look):**
- After TRF600, the area test is p ≤ 0.05 in **both halves in 10/60 runs**, and in at least one half in 25/60. For comparison, on substrate after TRF600 it is 0/200 in both halves and 9/200 in either.
- Adaptation leaks the most.
- Each of these runs was called "none" only because held-out decoding failed (median offset-null p ≈ 0.5).
- So the TRF removes most of a nonlinear response but leaves a rotating remainder. At 0.2 SD that remainder is too weak to decode. At a stronger acoustic drive it would likely pass decoding as well and be called a ring.

## Caveat that matters before freezing

**The planted acoustic signal is inside the TRF's model class.** It is the onset envelope, a TRF feature, convolved linearly with fixed kernels. Removing it is therefore the TRF's best case. Real auditory HFA is nonlinear in several ways:
- adaptation to repeated notes;
- spectral tuning;
- saturation.

A residual of such a response could survive as a "clock". Leakage of a planted **nonlinear** acoustic response through TRF600 has not been tested yet.

## Extended-TRF check (2026-12-03, `ext_check.py`, `contrasts_ext.py`)

The reading rule was written in `ext_check.py` before the run. 10 seeds; SMC and IFG; analyses trf600 and trfx (TRF600 plus 7 nonlinear features).

| Condition | trf600: ring (SMC + IFG) | trfx: ring (SMC + IFG) |
|---|---|---|
| none | 0/20 | 0/20 |
| nonlinear at 0.2 SD (3 kinds) | 0/60 | 0/60 |
| nonlinear at 0.5 SD (3 kinds) | 0/60 | 0/60 |
| clock ring 0.05 | 14/20 | 13/20 |
| clock ring 0.075 | 20/20 | 20/20 |
| linear acoustic 0.1 + clock ring 0.05 | 12/20 | **6/20** |
| adapting acoustic 0.2 + clock ring 0.075 | 19/20 | 20/20 |

**Rule results:**
- R1 (false positives) passes.
- R2 (nonlinear leakage) passes.
- R3 **fails** on one count: under a linear acoustic wave, trfx finds the 0.05 clock in 6/20 runs, against 10/20 required.

**Result: not frozen**, as the rule requires.

**Leftover rotation** (area p ≤ 0.05 in both halves; descriptive):
- trf600: 10/60 at 0.2 SD, 0/60 at 0.5 SD.
- trfx: 0/60 at 0.2 SD, 10/60 at 0.5 SD (mostly saturate).

**Reading (post hoc):**
- trf600 itself called no nonlinear response a ring at 0.5 SD, so the feared leakage at stronger drive did not appear.
- The extra features absorb part of a weak clock when sound and clock coexist.
