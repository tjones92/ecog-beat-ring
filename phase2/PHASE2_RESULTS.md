# Phase 2 results: frozen rule on the real Bellier HFA (2026-12-03)

Run: `run_phase2.py`. The freeze check passed: all 11 hashed files matched `phase1/freeze.json`.
Raw output: `phase2_results.csv`, `phase2_verdict.json` and `phase2.log`.
Block-average loops: `loops_<region>_<analysis>.npz`.

## Pre-specified results

| | Analysis | Outcome | p area (halves) | p decoding, offset null (halves) |
|---|---|---|---|---|
| **STG (426 ch): positive control** | main | **ring** | 0.0005, 0.0005 | 0.010, 0.010 (Fourier null 0.010, 0.010) |
| **SMC (389 ch): clock ring** | trf600 | **none** | 0.58, 0.32 | 0.97, 1.00 |
| **IFG (229 ch): clock ring** | trf600 | **none** | 0.20, 0.88 | 0.79, 0.91 |
| SMC: secondary check | trfx | none | 0.52, 0.33 | 0.87, 1.00 |
| IFG: secondary check | trfx | none | 0.20, 0.87 | 0.85, 0.84 |
| SMC: beat-locked of any origin | main | none | 0.56, 0.29 | 0.18, 0.50 |
| IFG: beat-locked of any origin | main | none | 0.25, 0.91 | 0.48, 0.19 |

**Verdict:**
- The positive control passes.
- **No clock ring in SMC or IFG.** Under the frozen sensitivity, this rules out a population clock ring above about **0.05 SD in SMC** and **0.07 SD in IFG**. These are 80%-detection amplitudes on substrate, with the clock on 25% of channels.
- SMC and IFG show no beat-locked activity of any kind under the main rule either. The main rule's 80% detection amplitude for a clock ring is about 0.045 SD in SMC and 0.049 SD in IFG.

## Descriptive

- **Without the flagged spike and drift channels:** every outcome is identical.
- **STG after TRF600 and after trfx: none.** The STG ring is fully accounted for by the acoustic model, as expected for auditory cortex.
- **Per patient** (≥ 4 clean channels in the region):

| Region | main | trf600 | trfx |
|---|---|---|---|
| STG (27 patients) | 1 ring, 7 locked | 0 | 1 locked |
| SMC (27) | 0 | 0 | 0 |
| IFG (26) | 0 | 0 | 0 |

## Reading

- STG carries a strong beat-locked rotation, and the sound explains it.
- SMC and IFG carry no detectable beat-locked population loop, whether clock-like or acoustic.
- The paper reports music-tracking SMC electrodes. That result comes from encoding models of the continuous HFA, not from beat-phase averages, so the two results don't conflict.
  - The SMC tracking presumably isn't phase-consistent at the beat across blocks, or it is below about 0.045 SD as a beat-phase loop.
  - This last point is a post hoc interpretation.
