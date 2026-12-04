# Phase 3 results: frozen tests B and C on the real Bellier HFA (2026-12-04)

Run: `run_phase3.py`. The freeze check passed: all 14 hashed files matched `freeze.json`.
Raw output: `phase3_results.csv`, `phase3_verdict.json`, `phase3_locking.csv` and `phase3.log`.

## Primary tests (TRF600 residual, alpha 0.0125 in both halves)

| Region | B_half | B_bar | C (grid-free) |
|---|---|---|---|
| **SMC** | none (area p 0.78, 0.33; decoding p 0.31, 0.36) | none (decoding p 0.92, 0.92) | **none** (beat p 0.052, 0.078; specificity p 0.052, 0.026) |
| **IFG** | none (decoding p 0.32, 0.23) | none (decoding p 0.35, 0.05) | **beat band only** (beat p 0.001, 0.0065; specificity p 0.73, 0.98) |

**Verdict: no claim in SMC or IFG.** There is no half-bar ring, no bar ring and no beat-specific grid-free rotation. The trfx labels are the same, and C on the unmodified signal gives the same outcome as on TRF600.

**IFG, C = "beat band only".** IFG has consistent lagged rotation among channels in the 1.40–1.95 Hz band. It is at least as strong in the flanking bands (the low band is stronger), so it is broadband slow lagged activity, not beat-rate-specific. This is the intrinsic-dynamics case that the specificity contrast was designed to reject.

## Positive controls (STG, unmodified signal)

| Test | Outcome | Reading |
|---|---|---|
| B_half | none | the song has little half-bar-specific acoustic rotation |
| B_bar | locked (decoding p 0.005, 0.005; area p 0.63, 0.80) | bar-level acoustic structure is decodable but doesn't rotate |
| C | beat band only (beat p 0.0005, 0.0005; specificity p 0.09, 0.13) | strong lagged rotation in the beat band, but the flanks are comparable |

**None of the three controls produced a "ring".**
- For B, that is plausibly because the song's acoustics have no strong rotating half-bar or bar component. Phase 2's STG ring was at the beat level, which B removes by design.
- For C, the known STG acoustic beat rotation (Phase 2) does show up in the beat band. It fails specificity because STG's lagged activity is broadband too: music has onsets at many rates, and there is intrinsic slow activity.
- **So on real data, C's specificity criterion is hard to pass even where a beat-rate rotation is known to exist.** Its null in SMC and IFG is correspondingly weak evidence.

## Locking to the song (descriptive)

- Median PLV of each patient's beat-band rotation phase against the song's beat grid:
  - over the whole song: 0.07–0.10;
  - within blocks: 0.52–0.54.
- **Post hoc chance level** (`phase3_locking_null_posthoc.csv`, beat grid circularly shifted 200 times): song 0.08–0.10, blocks 0.52–0.54.
- **Every value is at chance.** The within-block value of about 0.5 is the floor for narrowband activity in a 4.8 s window. Patients with p ≤ 0.05 against the shifted grid: STG 4/27, SMC 2/27, IFG 3/26, which is about what chance gives.
- The resemblance to the simulated drifting ring (0.07 / 0.57) is therefore not evidence of a drifting pulse. That simulation sat on the same floor.
- Lesson for any future design: the within-block PLV needs a chance level built in.

## Summary across Phases 2 and 3 (Bellier, passive listening, 29 patients)

- STG: a strong beat-level ring that the sound model fully explains.
- SMC and IFG show none of the following:
  - a beat-level ring (Phase 2; 80% limits 0.05 / 0.07 SD);
  - a half-bar or bar ring (Phase 3 B; about 0.06–0.09 SD);
  - a beat-specific grid-free rotation (Phase 3 C). The limit for C is about 0.15–0.3 SD, and C failed its own positive control on specificity, so this part rules out the least.
- A pulse that drifts against the song can be ruled out only if it is large.
