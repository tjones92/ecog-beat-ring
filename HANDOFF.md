# Handoff · Project 2: rhythmic entrainment rings in human ECoG (Pink Floyd primary)

**Written 2026-11-26 at the end of the planning and feasibility session. Start here in a new session.**
Full feasibility evidence: [FEASIBILITY.md](FEASIBILITY.md). Scripts and outputs: `phase0/`.

## 1. Goal, decided

**Primary goal:** find evidence of **rhythmic entrainment** in human cortex, in the form of **beat-locked rotational ("ring") population dynamics**. Test whether any ring reflects internal beat tracking rather than the acoustics.

**Primary dataset (decided): Bellier et al. 2023, Pink Floyd ECoG** (Zenodo [7876019](https://zenodo.org/records/7876019), CC-BY 4.0).

**Secondary (supporting, later): Asano lab auditory naming, ds006910.**
- It's the same rotation test on the medial SMA wall during the stimulus → speech transition.
- It isn't rhythmic, so it supports the story and the link to the Asano lab, not the entrainment claim.

**Why this order:**
- Pink Floyd is the only open intracranial dataset with a musical beat; nothing better was found in two web searches.
- Asano's open finger-tapping game (ds005931) was checked and isn't rhythmic: inter-tap CV 0.40.
- The ideal test, SMA rings during synchronized and continued tapping to a beat, needs new data. That's the ask to Asano's lab.

## 2. Context: Project 1 (done)

- **Repo:** `C:\Users\grohl\Documents\openmiir-project`, pushed to private GitHub `tjones92/openmiir-beat-manifolds`.
- **Docs:** root `README.md` and `report/OpenMIIR_Beat_Manifolds_Brief.pdf` (author: Timothy Jones).
- **Findings:**
  - Scalp EEG (OpenMIIR, N = 10) showed no ring in perception or imagery (0/10 each).
  - Beat-locking in perception looks sound-driven, about 150–300 ms after the beat.
  - A medial SMA clock projects to the scalp as a near-line (median axis ratio 0.06).
  - Pre-fix v1 audio (upstream OpenMIIR commit 69eaf40) was caught by a data audit.
- **Methods to carry over:**
  - pipeline chosen **blind on planted signals** in a scrambled substrate;
  - a decision rule **frozen with SHA-256 hashes** before a single real run;
  - **cross-validated PCA** on beat-phase averages;
  - the **leave-one-out signed-area U-statistic** tested by sign flips of per-unit influence terms. It rejects lines; scale-free winding and shuffle-null area tests failed on planted lines;
  - **audit the data before trusting it.**
- **Code to adapt:** `openmiir-project/experiment_5b/phase1_core.py` (`evaluate`, `_area`, `plane_pca`) and `phase1_sensitivity.py` (planting).

## 3. Primary dataset facts (verified in Phase 0)

| Fact | Value | Source |
|---|---|---|
| Patients / electrodes | 29 adults (16–60 yrs, Albany Medical Center); 2,668 electrodes released (paper analysed 2,379 "clean") | Zenodo coordinates, paper |
| Presentations | **One 190.72 s listen per patient** (8 patients had more than one recording; only the cleanest released) | paper |
| Signal released | Preprocessed **HFA 70–150 Hz at 100 Hz** (Hilbert over 20 Hz sub-bands, median CAR, robust scaling, 1 Hz high-pass). No raw data | Zenodo, paper |
| Stimulus released | `thewall1.wav` (44.1 kHz) plus 32- and 128-bin spectrograms at 100 Hz, aligned to the HFA | Zenodo |
| Coverage (FreeSurfer labels) | STG/transverse temporal 470 · pre/postcentral (SMC) 417 · IFG 257 · medial 19 · **SMA box 11 electrodes in 5 patients** | `phase0/bellier_coverage.csv` |
| Paper's significant electrodes | STG 236/424, SMC 45/389, IFG 17/229; "rhythm" subregion in bilateral mid-STG tuned to 6.66 Hz (16th notes) | paper |
| Tempo | **99.74 bpm** whole-song autocorrelation, about 317 beats, about 60 HFA samples per beat | `phase0/bellier_tempo.json` |
| Tempo by section | ≈ 100 bpm at 35–65 s and 130–190 s; **≈ 130 bpm, then ≈ 195 bpm, at 65–125 s**; sparse intro (0–30 s) | `phase0/bellier_tempo.png` |

**Key hypothesis lever (not yet confirmed):** the 65–125 s section's ≈ 4/3 periodicity probably comes from the dotted-eighth guitar delay. If so:
- acoustic periodicity ≈ 133 bpm;
- metrical beat = 100 bpm.

An acoustically driven loop should follow 4/3; a beat tracker should stay at 100. **Confirm by listening against a hand-made beat grid before relying on it.**

## 4. Already on disk

`C:\Users\grohl\Documents\ecog-state-space\` (not a git repo yet):

| Path | What |
|---|---|
| `FEASIBILITY.md` | Full Phase 0 report: datasets compared, audits, flags, sources |
| `phase0/bellier_audit.py` and outputs | Coverage by label, SMA box, tempo |
| `phase0/ds006910_*`, `phase0/sub-075_*` | Asano naming audits (cohort metadata, one-subject EDF audit) |
| `phase0/ds005931_*` | Finger-tapping check (not rhythmic) |
| `data/raw/bellier/` | 29 coordinate `.mat` files plus `thewall1.wav` (17 MB, MD5-verified), `manifest.txt` |
| `data/raw/ds006910/sub-075/` | One naming patient (337 MB) |
| `data/raw/ds005931/sub-07/` | One tapping patient (125 MB) |

**Python:** `C:\Users\grohl\Documents\openmiir-project\.venv\Scripts\python.exe` (3.14; mne, numpy, scipy, pandas, matplotlib; **no librosa**). Run with `-I` on downloaded data. **The machine has 7 GB of RAM:** process channels one at a time; a full-array Welch spectrum crashed.

## 5. Plan for the new session (Pink Floyd)

### Phase 0, remaining
1. **Download the HFA data (ask first):** 29 × `P*_HFA_data.mat`, **391 MB**, plus `thewall1_stim128.mat` (18.5 MB) and `thewall1_stim32.mat` (4.6 MB). Verify Zenodo MD5s, as `data/raw/bellier/manifest.txt` did for the first batch.
2. **Audit the .mat structure:**
   - sample count, which must be 19,072 at 100 Hz;
   - channel count against the coordinate files;
   - NaN or outlier masks;
   - whether bad channels are marked or already removed (2,668 coordinates vs 2,379 clean in the paper).
3. **Beat grid:**
   - Hand-map beats on `thewall1.wav`, the user's method in Project 1 (MIDI beat map, checked against onsets and by listening).
   - Mark the downbeat and bar structure, the intro, and section boundaries.
   - Confirm or reject the 4/3 delay hypothesis for 65–125 s.
   - Produce a click-track WAV for the user to verify by ear.
4. **Decide the resampling unit, since there are no trials:**
   - contiguous **blocks of bars** (e.g. 2–4 bars, about 5–10 s);
   - split the blocks into two interleaved halves for fitting and testing;
   - run sign-flip tests at the block level;
   - check how far HFA autocorrelation reaches, to set the minimum block length.

### Phase 1: choose everything blind on planted signals (as in Project 1)
- **Substrate:** the real HFA with blocks circularly shifted or time-reversed, which removes real beat locking.
- **Planted signals:**
  - a beat-phase ring in SMC;
  - a beat-locked line;
  - an acoustic-latency evoked response (STG, multi-latency travelling wave). In ECoG this genuinely rotates, so it **is expected to pass the area test**;
  - a ring locked to the 4/3 acoustic rate.
- **Measures:**
  - held-out beat-phase decoding (offset and Fourier-style nulls adapted to blocks);
  - the held-out signed-area U-statistic.
- **Acoustic control:** fit an encoding model (spectrogram plus onset TRF) on training blocks and test the residuals.
- **Freeze** the rule, region definitions (from FreeSurfer labels), inclusion and hashes before any real loop.

### Phase 2 and on: one frozen run, then pre-specified contrasts
- **STG ring** = positive control. It should pass, and it's acoustic.
- **Main test:** an SMC/IFG ring that survives the acoustic-model residual.
- **Clock vs sound:** in the 65–125 s section, compare rings at the beat rate (100) and at the acoustic rate (≈ 133).
- **Per-patient results plus a population summary**, by pooling electrodes across patients on the shared song timeline. That's valid here because everyone heard the same stimulus.

## 6. Known limits to state up front

- One song and one listen per patient: there are no repeated trials.
- Fixed tempo: a latency τ can't be told apart from τ − one beat, except through the 4/3 section and onset-free beats.
- **Almost no SMA coverage:** the medial-clock question belongs to ds006910 or to new data.
- HFA was preprocessed by the original authors (70–150 Hz). It can't be re-derived, so the band will differ from Asano's 70–110 Hz.
- Adults (Albany) vs children (Asano, median 14 yrs): never pool them.

## 7. Secondary track (ds006910), traps already found

- **BIDS "sessions" are one recording split into channel subsets** (event times identical): 95 trials, not 285, in sub-075. Merge by channel and never pool trials across sessions.
- **The EDFs hold bipolar derivations that include `bad` contacts.** Keep good/good pairs only (91 of 171 in sub-075). Medial coverage on paper ≠ usable pairs: sub-075 has no good/good SMA pair.
- **Coordinate space:** the README says MNI-305, but `coordsystem.json` says patient-native. The value ranges fit a template, and v1.0.2 updated the coordinates. Pin the version.
- **Cohort, good contacts:** 56 patients with SMA/pre-SMA contacts (37 with ≥ 3), 87 with ≥ 2 good contacts in each of STG, IFG and precentral; 9,518 good contacts (Kochi et al. used 9,178).
- **Full dataset is 47.9 GB:** download EDF headers first, then per patient. Ask before any large download.
- **Questions for the Asano lab:** is the session split intentional; which coordinate space is current; is there a patient key across ds006910, ds006914 and ds005545?

## 8. Working agreements

- Ask before every download, giving file names, source and size.
- Don't edit frozen or hashed files; exploratory work goes in new scripts and folders.
- Write each test down before summarizing its data, and label anything post hoc.
- Use they/them for anyone whose pronouns aren't stated.
