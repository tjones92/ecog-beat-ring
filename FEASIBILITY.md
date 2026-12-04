# Project 2 · Phase 0 feasibility: auditory-to-motor state-space dynamics in human iEEG

**Status: Phase 0 done, 2026-11-26.**
- **Step 1 (metadata):** dataset descriptions, BIDS sidecars for all 121 ds006910 subjects, participant tables and the two source papers.
- **Step 2 (approved downloads):** Bellier's 29 coordinate files and the song WAV (17 MB, checksums verified), and one median-size ds006910 subject, sub-075 (337 MB).

No hypothesis-relevant statistic was computed: no trajectories and no rotation measure. The only neural numbers below are sanity and artifact checks. The step 2 results are in [Phase 0 step 2](#phase-0-step-2-results) and change several earlier statements.

## Short answer

1. **Make Asano's naming data the core, not the second half.** His lab has openly released (CC0) iEEG from **121 patients doing auditory naming** (ds006910) and **110 doing visual naming** (ds006914), with the same response marker. Kochi et al. report that 104 patients did both tasks. Counting only contacts the dataset marks `good`, **56 of the 121 auditory-naming patients have subdural contacts on the medial SMA/pre-SMA surface** (37 with ≥ 3; 213 contacts). That's the cortex Project 1 showed is close to invisible from the scalp. **87 have ≥ 2 good contacts in each of STG, IFG and precentral.** That supports a stronger question than "track trajectories from 401 to 501": **do the auditory and visual routes converge on a shared pre-articulatory population state, and does the geometry of the trajectory predict response time on held-out trials?** The 4D maps and transfer-entropy atlases in Asano's papers show *where and when* high-gamma moves. A cross-validated state-space analysis asks something they don't: what *shape* the whole population trajectory has, and whether that shape is shared across input modalities.
2. **Keep Bellier's Pink Floyd data as a smaller, honest Part A.** It's open (CC-BY), small (about 450 MB, already processed to 70–150 Hz HFA at 100 Hz), and it's the only open intracranial music dataset I found. But three things limit what it can show:
   * Each patient has **one 190.72 s listen**, so there are no repeated trials.
   * Coverage is **lateral frontotemporal**. The released coordinates confirm it: 11 electrodes in 5 patients fall in the SMA box, against 213 good contacts in 56 patients in ds006910.
   * The tempo is **99.7 bpm**, but it isn't uniform. Between about 65 and 125 s the dominant periodicity jumps to about 4/3 of the beat (≈ 130 bpm), which fits the song's dotted-eighth guitar delay. If listening confirms it, that section is the best clock-vs-sound lever in the song: the sound repeats at ≈ 133 bpm while the felt beat stays at 100.

   So it works as an intracranial **positive control**: an STG ring is expected from acoustics alone. On top of that, it can test whether a rotation survives in sensorimotor cortex (SMC) and IFG after an acoustic encoding model is removed. It can't test for an SMA clock.
3. **No open iEEG dataset fits the primate rhythmic-tapping paradigm.** I found none with beat tapping, synchronization–continuation, or SMA-focused music. Asano's open finger-tapping datasets (Speed Match, Memory Matrix) are reaction-time games, not rhythmic tasks.
4. **Asano's epilepsy 4D work comes in best as an analysis layer, not as a separate dataset.** For example, map each electrode's contribution to the held-out trajectory on the cortex over time, in the same space and form as his 4D high-gamma maps. Then ask whether trajectory-critical sites sit inside or outside the excluded epileptic channels. His sleep/HFO datasets (114–185 patients, with surgical outcomes) are a different project; see "Other candidates".

## Datasets checked

| Dataset | What it is | N | Size / format | License | Fit |
|---|---|---:|---|---|---|
| **ds006910** Auditory Naming EC (Kochi … Asano) | Spoken question → overt one-word answer | 121 | EDF, 1 kHz, events in the EDF (401/402/501); see the audit below | CC0 | **Core** |
| **ds006914** Visual Naming EC (same authors) | Picture → overt naming; events 401/501 | 110 | EDF | CC0 | **Core** (modality comparison) |
| ds005545 Auditory naming (Kanno … Asano) | Same task; dynamic causal tractography paper; MNI-305 stated explicitly | 106 | EDF | CC0 | Probably overlaps ds006910; patient IDs don't map |
| **Bellier 2023** (Zenodo 7876019) | Passive listening to *Another Brick in the Wall, Pt 1* | 29 | 29 × HFA .mat (5–37 MB), MNI coordinates, WAV + spectrograms; **≈450 MB** | CC-BY 4.0 | **Part A** (control + residual test) |
| ds005931 Visuomotor (Ueda, Asano) | Speed Match game; finger taps (101) | 8 | EDF | CC0 | Weak: not rhythmic, small N |
| ds004770 Gameplay (Ueda … Asano) | Memory Matrix; taps 401/501 | 10 | EDF | CC0 | Weak |
| ds004551 Slow-wave sleep (Sakakura … Asano) | Interictal sleep; HFO modulation index; MNI-305 | 114 | EDF | CC0 | Different project (epilepsy biomarkers) |
| ds006107 Neural spatial volatility (Kuroda, Asano, Nakasato) | Interictal; surgical outcome in participants.tsv | 166 | EDF | CC0 | Different project |
| ds005398 Open iEEG (Zhang … Asano … Nariai) | Sleep iEEG, HFO derivatives, resection and outcome | 185 | EDF | CC0 | Different project |

## ds006910 metadata audit

Method: BIDS sidecars for all 121 subjects, read through the GitHub mirror of the dataset (HEAD = v1.0.2). Script: [`phase0/ds006910_audit.py`](phase0/ds006910_audit.py).
* **Region counts** use coarse MNI-305 boxes, not an atlas, so treat them as screening numbers:
  - SMA/pre-SMA: |x| ≤ 15, −25 ≤ y ≤ 30, z ≥ 40;
  - STG: |x| ≥ 50, −50 ≤ y ≤ 10, |z| ≤ 12;
  - precentral: |x| ≥ 35, −25 ≤ y ≤ 5, 20 ≤ z ≤ 65;
  - IFG: |x| ≥ 35, 5 ≤ y ≤ 40, −5 ≤ z ≤ 30.
* **EDF sizes** come from the git-annex keys, without downloading anything.

Counts in this table include all contacts, whatever their status. The good-contact counts are in step 2 below.

| Item | Result |
|---|---|
| Subjects | 121 |
| Sessions per subject | 3 for most (83). Range 1–6; 2 subjects have only 1. **In sub-075 these "sessions" are one recording split into channel subsets; see step 2** |
| Raw size | **47.9 GB** total; median 337 MB per subject (32 MB – 1.3 GB) |
| Channels (sidecars) | 15,544 contacts, all typed **ECOG** (subdural); median 112 electrodes per subject (34–160). The EDFs themselves hold **bipolar derivations**, not these monopolar contacts (step 2) |
| Sampling | 1000 Hz for every channel; 60 Hz line frequency |
| Channel status | Median 66% marked `good` per subject. Every subject has excluded channels, presumably epileptic or artifactual sites |
| Coordinates | Every subject lies within x −69…70, y −104…69, z −48…78. That fits a template brain, not patient-native scanner space, despite `coordsystem.json` (flag 1) |
| **Medial SMA / pre-SMA** | **60 subjects with ≥ 1 electrode, 48 with ≥ 3; 280 electrodes.** Medial surface overall (|x| ≤ 15): 106 subjects, 1,486 electrodes |
| STG | 116 subjects (114 with ≥ 3); 1,117 electrodes |
| Precentral | 117 subjects (116 with ≥ 3); 1,489 electrodes |
| IFG | 112 subjects (103 with ≥ 3); 1,128 electrodes |
| STG + precentral + IFG, ≥ 2 each | **104 subjects** |
| SMA and STG both covered | 57 subjects |

**Why the medial coverage matters.** Project 1's main biophysical finding was that a clock on the SMA medial wall collapses to a near-line at the scalp. This cohort has direct subdural recordings from that wall in about half the patients, alongside STG, IFG and precentral sites. The naming task isn't rhythmic, so it can't test a *beat* clock. It can test whether SMA and pre-SMA population activity rotates on the way from stimulus to speech onset, which is the kind of medial-wall dynamics Project 1 showed the scalp can't resolve. That gives the two projects a direct scientific link, not just a shared method.

## Bellier (Pink Floyd) facts that shape Part A

* **One recording per patient, 190.72 s.** HFA and spectrograms are aligned at 100 Hz. Eight patients had more than one recording, and only the cleanest was released.
  * Consequence: the split-half and trial-level sign-flip design from OpenMIIR has no trials to split.
  * The resampling unit becomes **contiguous blocks of bars**: fit on alternating sections, test on the others.
  * Significance comes from block-level sign flips, with blocks long enough (≥ 2 bars) to absorb HFA autocorrelation.
* **99.74 bpm over the whole song, about 317 beats**, roughly 60 samples per beat at 100 Hz (from the WAV, step 2). That's enough cycles, but at one tempo a latency τ can't be told apart from τ − one beat.
* **Coverage (paper):** 2,379 clean electrodes (1,479 left, 900 right), 28 unilateral patients, "dense, bilateral, predominantly frontotemporal". Significant electrodes: STG 236 of 424, SMC 45 of 389, IFG 17 of 229. The released coordinates, all 2,668 electrodes with FreeSurfer labels, confirm almost no medial coverage (step 2).
* **The paper already reports a "rhythm" STG subregion** in bilateral mid-STG, tuned to the 6.66 Hz sixteenth-note rate. A beat-locked loop there is expected and acoustic. That makes it the positive control.
* **Band: 70–150 Hz**, built from 20 Hz sub-bands with a Hilbert envelope, median CAR, robust scaling, 1 Hz high-pass. Raw data aren't released, so this can't be changed to 70–110 Hz.
* **Adults (16–60 years), Albany Medical Center.** Asano's cohort is mostly children (median age 14). Don't pool the two.

**What Part A can test, given those limits:**
1. **Positive control:** a held-out rotation in STG at the beat rate.
2. **The main test:** does any held-out rotation survive in SMC or IFG after subtracting an acoustic encoding model (spectrogram plus onset TRF, fit on training blocks)?
3. **Clock vs sound:** use what the song itself offers in place of a tempo change. That means beats with no acoustic onset (held notes, rests), and how phase-locking builds up at section starts compared with what the acoustic model predicts.

## Recommended design for the core (ds006910 + ds006914)

**Question.** In human cortex, how does the population high-gamma state move from hearing or seeing a stimulus to overt speech? Specifically:
- Does it converge on a **modality-independent pre-articulatory state**?
- Is that transition **rotational** in precentral and IFG sites?
- Does trajectory geometry (speed, path length, time of arrival at the shared state) **predict response time** on held-out trials?

**Carried over from OpenMIIR:**
* Pipeline and decision rule chosen **blind on planted signals** in a scrambled substrate, then frozen with file hashes before the real run.
* **Cross-validated** subspaces: fit on half the trials, measure on the other half.
* The **leave-one-out signed-area U-statistic**, applied to event-locked condition averages. It still rejects lines and non-rotating responses. Planted multi-latency evoked waves will show how often a non-rotational travelling response passes, as the ERP control did on the scalp.
* **An audit before any analysis.** In this cohort that covers event codes, the coordinate space (see the flags below), line noise, and overt-speech muscle artifact.

**New for this data:**
* **Population across patients.** Electrodes from different patients are pooled on condition-averaged, time-locked trajectories, which is standard for pseudo-populations. Trials are split within each patient.
* **Inclusion written down before looking:** coverage of STG, IFG and precentral; at least N valid trials; artifact-free, non-epileptic sites by the dataset's own channel status. Take everyone who qualifies, not a hand-picked 10–15.
* **Band:** 70–110 Hz with the bipolar derivations the EDFs already contain, matching Kochi et al. That also avoids the 120 Hz harmonic of 60 Hz line noise.
* **Unit of data:** one recording per patient. Its channels are spread across the BIDS "sessions" files, which are merged by channel; trials are never pooled across them (step 2). Keep only bipolar channels whose **both** contacts are `good`.
* **Muscle-artifact control at 501.** Overt speech puts broadband EMG into high-gamma at temporal-pole and ventral sites. Pre-specify:
  - analyses that stop at response onset;
  - a broadband-slope check (EMG is flat out to 200+ Hz, where cortical HFA falls off);
  - exclusion of the electrodes most affected.

  Kochi et al. don't describe how they handled this.
* **Linking patients across the two tasks.** Participant IDs and row order don't match between ds006910 and ds006914 (demographics agree in only 2 of 110 rows). Linking the 104 patients who did both needs electrode-coordinate fingerprints or the authors' key. Without a link, compare the two at the population level.

**What would be new to Asano's lab:** a held-out, geometry-level description of the same 4D data, a modality-convergence test, and RT prediction from trajectory geometry. Their transfer-entropy atlas already covers which regions drive which, and when. Read Kochi et al. 2026 (NeuroImage 340:122236) and Kanno et al. 2025 (bioRxiv) closely first, so the pitch extends their maps rather than repeating them.

## Data-integrity flags

1. **Coordinate space is ambiguous in ds006910.**
   - The README says "MNI-305".
   - `coordsystem.json` says `"Other"`: post-implant CT co-registered to pre-implant MRI in **patient-native RAS**.
   - Version 1.0.2 (2026-10-24) changelog: "Updated electrode coordinates". The paper cites v1.0.1.

   Which space the published coordinates are in decides every region assignment. Check it against the audit's coordinate ranges and one patient's anatomy before using any ROI.
2. **Version drift.** The dataset has three tags (1.0.0, 1.0.1, 1.0.2). Listings give 119 or 121 patients. Pin one version and record its DOI.
3. **No `events.tsv`.** Events exist only as EDF annotations. Checked in sub-075: they're clean (step 2).
4. **No patient key across ds006910, ds006914 and ds005545** (see above).
5. **Bellier tempo:** the text says 99 bpm and the figure caption says 100 bpm. The WAV gives 99.74 bpm overall, but the middle section is ambiguous (step 2), so a hand-checked beat grid is still needed.
6. **"Sessions" that aren't sessions; bipolar EDFs that include bad contacts.** Found in step 2.

## Other candidates (not recommended for this project)

* **Epilepsy-biomarker datasets** (ds004551 sleep, 114 patients; ds006107 spatial volatility, 166 with outcomes; ds005398, 185 with HFO and resection):
  - Large and CC0, and closest to Asano's clinical 4D mapping.
  - But they're interictal and sleep recordings, so they have no auditory-motor task.
  - They would make a good *third* project, e.g. HFO spatial volatility re-tested with the same blind-calibration and hash-lock approach. They don't fit the state-space theme.
* **AJILE12 (DANDI 000055):** naturalistic ECoG with pose tracking. No rhythm task.
* **Scalp music EEG** (MUSIN-G, MET): not intracranial.

## Phase 0 step 2 results

Downloaded with your OK, into `data/raw/` (not version-controlled):
- **Bellier:** 29 coordinate `.mat` files plus `thewall1.wav`, 17 MB, Zenodo MD5s verified.
- **ds006910:** sub-075 with all sidecars, 337.06 MB, matching the annex sizes.

Scripts and outputs are in `phase0/`.

### ds006910, sub-075 ([`ds006910_subject_audit.py`](phase0/ds006910_subject_audit.py), [`sub-075_audit.json`](phase0/sub-075_audit.json), [`sub-075_audit.png`](phase0/sub-075_audit.png))

| Check | Result |
|---|---|
| **The three "sessions" are one recording** | Event onsets are identical to the sample in ses-1, ses-2 and ses-3, the DC channels are byte-identical, and the durations are 936.0–936.3 s. Each "session" holds a different channel subset: grid A in ses-1, and grid B horizontal and vertical pairs in ses-2 and ses-3. **95 trials, not 285.** Treating sessions as runs would count every trial three times |
| **EDF channels are bipolar derivations** | 171 unique pairs such as `A1-A2` and `B10-B18`, plus 2 DC channels. The sidecars list 128 *monopolar* contacts. Pair midpoints come from `electrodes.tsv` |
| **Bipolar pairs include bad contacts** | Every one of the 128 contacts appears in some pair, including the 42 marked `bad` (34 "spiking", 8 "artifact"). Only **91 of 171 pairs are good/good**; 50 are bad/bad. Filtering is up to the analyst |
| Pair spacing | Median 10 mm, range 2.9–33 mm. Some pairs aren't adjacent contacts |
| Events | 401/402/501 always in complete stimulus → offset → response triplets: 95 of 95 |
| Stimulus duration (402 − 401) | 1.79 s (1.76–1.94 s). Unusually uniform for spoken questions; probably length-normalized stimuli (check against the paper's stimulus set) |
| Response time (501 − 402) | Median 1.69 s (0.56–4.41 s). Kochi et al. report a cohort median of 1.46 s |
| Inter-trial interval | Median 6.8 s, so there's room for a −600 to −200 ms baseline and post-response windows |
| Line noise | Small: 60/120/180/240 Hz peaks ≤ 1.8 dB above neighbouring bins in the median bipolar PSD |
| DC channels | Flat around events. They don't look like a microphone or photosensor, so 501 can't be checked against audio |
| Sanity: auditory response | Good/good STG pairs rise **+3.2 dB** (median, max 4.7) in 70–110 Hz during the 0–500 ms after question onset; precentral and IFG don't |
| Speech-EMG screen (0–500 ms after 501) | No pair exceeds +3 dB at 200–300 Hz. Responsive pairs rise more at 70–110 Hz than at 200–300 Hz (max 4.8 vs 1.7 dB), the cortical rather than EMG signature. This patient has few ventral-temporal pairs, so repeat the screen cohort-wide |
| **Usable SMA for this patient** | 6 SMA-box contacts, 3 of them `good`, but **no good/good SMA pair**. Medial coverage on paper doesn't guarantee usable medial bipolar channels |

### ds006910 cohort, good contacts only ([`ds006910_cohort_good_audit.py`](phase0/ds006910_cohort_good_audit.py))

Same boxes as above, counting only contacts with `status = good`. Total good contacts: **9,518** (median 80 per patient), close to the 9,178 artifact-free, non-epileptic sites Kochi et al. analysed. So `good` appears to match their inclusion.

| Region | All contacts: patients (≥ 3) · contacts | **Good contacts: patients (≥ 3) · contacts** |
|---|---|---|
| SMA / pre-SMA | 60 (48) · 280 | **56 (37) · 213** |
| Medial surface, any | 106 (95) · 1,486 | 102 (90) · 1,115 |
| STG | 116 (114) · 1,117 | 110 (101) · 851 |
| Precentral | 117 (116) · 1,489 | 115 (110) · 1,284 |
| IFG | 112 (103) · 1,128 | 110 (94) · 884 |
| STG + precentral + IFG, ≥ 2 good each | | **87 patients** |
| SMA + STG + precentral, ≥ 2 good each | | **41 patients** |

These are contact counts. Usable *bipolar* channels need both contacts good, which is fewer, as sub-075 shows. The pre-registered inclusion rule should be written in good/good bipolar pairs per region. Computing that needs each patient's EDF header, which holds the pair list, so it can only be done once the full data are downloaded.

### Bellier ([`bellier_audit.py`](phase0/bellier_audit.py), [`bellier_coverage.csv`](phase0/bellier_coverage.csv), [`bellier_tempo.png`](phase0/bellier_tempo.png))

| Check | Result |
|---|---|
| Electrodes released | 2,668 across 29 patients, each with a FreeSurfer (Desikan) label. That's more than the 2,379 "clean" electrodes in the paper, so the release isn't artifact-filtered |
| By label | STG/transverse temporal 470 · pre/postcentral (SMC) 417 · IFG 257 · medial labels 19 (15 of them medial orbitofrontal) |
| **SMA box** | **11 electrodes in 5 patients** (P11 has 5; P20 has 3). The medial clock question can't be asked here |
| Tempo | **99.74 bpm** whole-song autocorrelation, about 317 beats. 20 s windows sit at ≈ 100 bpm for 35–65 s and 130–190 s. They jump to ≈ 130 and ≈ 195 bpm in 65–125 s, and the intro (0–30 s) is sparse |

**Reading.** The intro and the 65–125 s section don't carry a clean acoustic beat at 100 bpm. One plausible cause is the dotted-eighth delay on the guitar, which would put acoustic periodicity at 4/3 of the beat. That needs confirming by ear against a hand-made beat grid, as in Project 1. If confirmed, the section separates acoustic periodicity (≈ 133 bpm) from the metrical beat (100 bpm): an acoustically driven loop should follow the 4/3 rate, and a beat tracker should stay at 100. It's still one song and one listen per patient.

### ds005931 Speed Match (Asano lab finger tapping): checked 2026-11-26 ([`ds005931_audit.py`](phase0/ds005931_audit.py), [`ds005931_tap_timing.py`](phase0/ds005931_tap_timing.py))

* **Coverage is good for its size.** 8 patients, all ECoG at 1 kHz, about 50–125 MB each. **5 of 8 have 7–12 good SMA-box contacts**, and most have precentral contacts. Same structure as ds006910: in sub-07, ses-01 and ses-02 are one recording (identical 235 tap events) split into grid A and grid B, here average-referenced (`A1-AV`).
* **The tapping is not rhythmic.** In sub-07 (downloaded, 125 MB), inter-tap intervals within game rounds have a median of 0.94 s (10–90%: 0.64–1.50 s) and **a coefficient of variation of 0.40**. Lag-1 autocorrelation is 0.27, with 5 breaks between rounds. Taps are paced by the visual cards (reaction-time responses), not by an internal beat. For comparison, synchronization and self-paced rhythmic tapping usually have a CV of about 0.03–0.10.
* **Verdict: not a rhythmic-entrainment dataset.** It could serve as a small motor control: SMA and precentral activity around discrete, stimulus-paced presses, where a movement-locked rotation without a beat would be expected. That isn't needed for the main goal.

## Revised plan

1. **Core: ds006910 (auditory) + ds006914 (visual), with SMA as a named region.**
   - Population: every patient meeting a written-down rule in good/good bipolar pairs.
   - Expected: about 80 or more for STG/IFG/precentral and about 35–40 including SMA; firm numbers once headers are read.
   - Questions: a medial-wall (SMA/pre-SMA) rotation test on the way to speech, in the cortex Project 1 showed is hidden from the scalp; modality convergence; RT prediction.
2. **Part A: Bellier**, as the music positive control plus an acoustic-residual test in SMC, and the 4/3 cross-rhythm section if listening confirms it.
3. **Next data step:** the full ds006910 (47.9 GB) is too large to fetch casually. Download **headers first**, then data per patient as each one passes inclusion. Before any trajectory is computed:
   - merge "sessions" by channel;
   - keep only good/good pairs;
   - write the inclusion rule down;
   - run the EMG screen cohort-wide.
4. **Ask the authors** (a natural point of contact with the Asano lab):
   - Is splitting each recording across BIDS "sessions" by channel group intentional?
   - Which coordinate space is current in v1.0.2?
   - Is there a patient key linking ds006910, ds006914 and ds005545?

## Sources

[ds006910](https://github.com/OpenNeuroDatasets/ds006910) · [NEMAR ON006910](https://nemar.org/dataset/on006910) · [ds006914](https://github.com/OpenNeuroDatasets/ds006914) · [ds005545](https://github.com/OpenNeuroDatasets/ds005545) · [ds005931](https://openneuro.org/datasets/ds005931) · [ds004770](https://openneuro.org/datasets/ds004770) · [ds004551](https://nemar.org/dataset/on004551) · [ds006107](https://openneuro.org/datasets/ds006107) · [ds005398](https://openneuro.org/datasets/ds005398/versions/1.0.0) · [Kochi et al. (PMC)](https://pmc.ncbi.nlm.nih.gov/articles/PMC13659335) · [Kanno et al. (bioRxiv)](https://www.biorxiv.org/content/10.1101/2025.03.07.641428v1.full) · [Bellier et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10427021/) · [Bellier data, Zenodo](https://zenodo.org/record/7876019) · [Nakai et al. 2017, 3D/4D mapping of speech and language](https://pmc.ncbi.nlm.nih.gov/articles/PMC5405238/) · [4D map of the early visual system](https://pmc.ncbi.nlm.nih.gov/articles/PMC5743586/) · [Asano publications](https://neurology.med.wayne.edu/asano-publications) · [HFO spatial volatility abstract](https://aesnet.org/abstractslisting/spatial-volatility-rather-than-local-value-of-high-frequency-oscillations-localizes-the-epileptogenic-zone-an-international-multi-center-study) · [AJILE12 / search notes](https://github.com/dmarzzz/awesome-open-neuro-data)
