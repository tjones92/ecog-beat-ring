# HFA audit: results (2026-12-01)

Script: `bellier_hfa_audit.py`. Its checks were written before any data were summarized. Outputs:
- `bellier_hfa_audit.json`
- `bellier_hfa_channels.csv`, one row per channel
- `bellier_hfa_audit.png`

Downloads: 29 × `P*_HFA_data.mat` plus `thewall1_stim32.mat` and `thewall1_stim128.mat`, 414 MB. All 31 match Zenodo on size and MD5 (`data/raw/bellier/manifest_hfa.txt`).

## Pre-specified checks

| Check | Result |
|---|---|
| 1. Integrity | All 29 files: `ecog` and `artifacts` are 19072 × n_ch, fs = 100. No issues. |
| 2. Channels vs coordinates | n_ch = n_coords for every patient; 2,668 in total. |
| 3. Bad channels | **Marked, not removed.** `dataInfo` lists the reference (25), noisy (98) and epileptic (151) channels, 1-based; one reference channel is also in the noisy or epileptic list. **Clean = 2,395** (paper: 2,379). By region, clean counts are STG 426, SMC 389 and IFG 229. The paper's are STG 424, SMC 389 and IFG 229, so SMC and IFG match exactly and STG is off by 2. The remaining difference of 16 is unexplained (possibly a later exclusion in the paper). |
| 4. Values | No NaN or Inf values and no all-zero channels. Clean channels: median 0.03, MAD 0.13, SD 0.22, floor around −0.45. This is robust-scaled but not z-scored. The artifact mask covers 1.8% of samples on average; P8 has 15% and P14 19% of time points with any channel masked. |
| 5. Stimulus | `stim32` is 19072 × 32 and `stim128` is 19072 × 128, with centre frequencies in `CF32`/`CF128`. Both are aligned to the HFA. |
| 6. Block length | Median lag at which the autocorrelation first drops below 0.05: 0.2–0.4 s in every region. The 95th percentile over all clean channels is 2.31 s (SMC 2.94 s). **Under the rule fixed beforehand, the minimum block is 2 bars (4.82 s).** |

## Post hoc checks (labelled; not decisions)

- **Extreme values.** The artifact mask catches the worst sample (172). Outside the mask, 29 clean channels still have samples above 10, against a typical maximum of 1.7 (the highest is 25.9; P12 ch47 has 79 such samples). These could be large genuine responses or residual artifacts. **How to handle them (clip, robust transform, or exclude) is a Phase 1 decision, to be made on planted data.**
- **7 slowly drifting clean channels** never drop below 0.05 autocorrelation within 30 s: P13 ch70, P18 ch6/123/128, P21 ch52 and P28 ch6/7. Their autocorrelation at 1 bar is 0.14–0.36. Whether to keep them is also a Phase 1 decision.
- **SMC's 95th-percentile reach (2.94 s)** is above one bar but below two, so the 2-bar minimum covers it.
