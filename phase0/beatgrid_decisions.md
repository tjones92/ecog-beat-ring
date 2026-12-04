# Beat grid: decisions (2026-12-01)

Source: `wall1.mid` (hand-mapped by the user) → `phase0/bellier_beatgrid.csv` via `bellier_beatgrid.py`.

1. **The hand map is the reference beat grid, used as is (no offset correction).**
   - The beats come about 35 ms before the onset-flux peak, and this lag is constant across the song with no drift.
   - The user's reasoning: the guitar, the rhythmic backbone of the piece, swells into each note quickly rather than striking it. Beat placement by a human ear is the right analogue for human beat sense.
   - Consequence: latencies are reported relative to the perceived beat, not the acoustic onset peak. Any acoustic-latency comparison should state this ~35 ms difference.
2. **Local tempo irregularities are kept as is** (for example beat 108 at 65.78 s, 113.6 bpm). The recording wasn't made to a metronome, so the tempo drifts in places, and hand-mapping is only so precise.
3. **The user listened to the click track and confirmed it** (`thewall1_clicks.wav`).
4. **Usable beats:**
   - Beats 0–1 are a count-in before `[music_start]` and are excluded.
   - Beat 315 (190.90 s) falls after the end of the WAV/HFA (190.72 s) and is excluded.
   - Phase is defined between beats 2 and 314.
5. **The 4/3 hypothesis is rejected** by the criterion written before the test (Test B in `bellier_beatgrid.py`).
   - The 65–125 s section has no extra dotted-eighth (4/3 cycles per beat) periodicity.
   - The earlier "≈130 bpm" readings came from the highest point of a flat autocorrelation (post hoc check, `bellier_beatgrid_followup.py`).
   - The 4/3 section is therefore **dropped as the lever for separating clock from sound**. A replacement goes into Phase 1 design.
   - Caveat: spectral flux may miss soft delay echoes.
