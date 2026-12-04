"""Tap-interval analysis for ds005931 sub-07 (is Speed Match tapping rhythmic?). Events only."""
import json, mne, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
mne.set_log_level("ERROR")
r = mne.io.read_raw_edf("data/raw/ds005931/sub-07/ses-01/ieeg/sub-07_ses-01_task-game_run-01_ieeg.edf")
t = np.sort(r.annotations.onset[r.annotations.description == "Trigger-101"])
ioi = np.diff(t)
blocks = np.split(ioi, np.where(ioi > 5)[0])          # gaps > 5 s separate game rounds
within = ioi[ioi <= 5]
lag1 = np.corrcoef(within[:-1], within[1:])[0, 1]
res = dict(taps=int(len(t)), span_s=round(float(t[-1] - t[0]), 1), gaps_gt5s=int((ioi > 5).sum()),
           ioi_within_median_s=round(float(np.median(within)), 3), ioi_q10_q90=[round(float(x), 3) for x in np.quantile(within, [.1, .9])],
           cv_within=round(float(within.std() / within.mean()), 3), lag1_autocorr=round(float(lag1), 3),
           implied_rate_bpm=round(60 / float(np.median(within)), 1))
json.dump(res, open("phase0/ds005931_sub-07_taps.json", "w"), indent=1)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.3))
ax[0].plot(t[1:], ioi, ".", ms=4); ax[0].set_ylim(0, 6); ax[0].set_xlabel("time (s)"); ax[0].set_ylabel("inter-tap interval (s)")
ax[1].hist(within, 40); ax[1].set_xlabel("inter-tap interval (s), gaps ≤ 5 s")
fig.suptitle("ds005931 sub-07 · Speed Match taps"); fig.tight_layout(); fig.savefig("phase0/ds005931_sub-07_taps.png", dpi=120)
print(res)
