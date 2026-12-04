# Beat-locked rotational dynamics in human ECoG (Bellier et al. 2023 data)

This project tests whether human sensorimotor or inferior frontal cortex carries a beat-locked rotational "clock" while people listen to music. It follows up the scalp-EEG project at https://github.com/tjones92/openmiir-beat-manifolds.

**Summary:** `report/Bellier_ECoG_Beat_Ring_Brief.pdf` (2 pages).

**Result:**
- STG shows a strong beat-level ring, and an acoustic encoding model fully explains it.
- SMC and IFG show no ring in any pre-registered test:
  - beat level, as a ring or as any beat-locked activity;
  - half-bar and bar level;
  - a grid-free test for a pulse that drifts against the song.

| Folder | Contents |
|---|---|
| `phase0/` | hand-mapped beat grid (`wall1.mid`); dataset audits |
| `phase1/` | blind calibration on substrate with planted signals; the clock-vs-sound contrast; `FROZEN.md` + `freeze.json` (SHA-256 of every file the Phase 2 run depends on) |
| `phase2/` | the pre-registered run; `run_phase2.py` refuses to run if any hash differs |
| `phase3/` | three further tests: design, blind validation, freeze, run |
| `project3/` | exploratory viability look at ds006910 (3 discovery patients); not a finished analysis |
| `report/` | hero figure and brief (`make_hero_figure.py`, `build_brief.py`) |

**Data are not included.** Bellier HFA: Zenodo 7876019 (`data/raw/bellier/manifest_hfa.txt` lists the files and MD5s). ds006910: OpenNeuro.

The song audio is not included either; the click track built on it is excluded for copyright.
