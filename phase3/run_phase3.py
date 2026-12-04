"""Phase 3 on the real (unshuffled) Bellier HFA. Refuses to run unless phase3/freeze.json exists and
every hashed file (this script included) matches it.

Pre-specified (phase3/FROZEN.md):
  Primary, SMC and IFG on the TRF600 residual, alpha 0.0125 in both halves:
    B_half  half-bar ring (2-beat cycle, odd harmonics, PCA plane, frozen three-way rule, 200 draws)
    B_bar   bar ring (4-beat cycle, odd harmonics)
    C       grid-free beat-band rotation (held-out imaginary coherency) that also beats the flanks
  Secondary label: the same tests on the trfx residual.
  Positive controls: STG on the unmodified signal (all three tests); STG on TRF600 reported.
  Descriptive: C on the unmodified SMC/IFG signal; for C, the locking of each patient's rotation
  phase to the song's beat grid (PLV), overall and within blocks.
python -I phase3/run_phase3.py
"""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FREEZE = ROOT / "phase3/freeze.json"
if not FREEZE.exists():
    sys.exit("REFUSED: phase3/freeze.json missing (Phase 3 rule not frozen)")
fz = json.loads(FREEZE.read_text())
bad = [f for f, h in fz["sha256"].items() if hashlib.sha256((ROOT / f).read_bytes()).hexdigest() != h]
if bad:
    sys.exit(f"REFUSED: hash mismatch for {bad}")
print(f"freeze OK ({len(fz['sha256'])} files, frozen {fz['frozen']})", flush=True)

sys.path.insert(0, str(ROOT / "phase3"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from p3core import BANDS, DRAWS, CycleBlocks, odd_W, run_rule_fit, test_c  # noqa: E402
from scipy.signal import butter, sosfiltfilt  # noqa: E402
from contrasts import TRF  # noqa: E402
from contrasts_ext import TRFX  # noqa: E402
from core import FS, fourier_draws, load_region, offset_draws  # noqa: E402

OUT = ROOT / "phase3"
CB = {1: CycleBlocks(1), 2: CycleBlocks(2), 4: CycleBlocks(4)}
B = CB[1]
OW = {2: odd_W(CB[2]), 4: odd_W(CB[4])}
models = {"main": None, "trf600": TRF(B, 0.6), "trfx": TRFX(B)}
PLAN = {"STG": {"main": ("B_half", "B_bar", "C"), "trf600": ("B_half", "B_bar", "C")},
        "SMC": {"trf600": ("B_half", "B_bar", "C"), "trfx": ("B_half", "B_bar", "C"), "main": ("C",)},
        "IFG": {"trf600": ("B_half", "B_bar", "C"), "trfx": ("B_half", "B_bar", "C"), "main": ("C",)}}
COLS = (["region", "input", "test", "n_ch", "outcome"]
        + [f"{k}_{i}" for k in ("p_area", "p_dec_off", "p_dec_four", "decoding", "area", "p_beat", "p_spec",
                                "stat_beat", "stat_low", "stat_high") for i in (0, 1)])
res_csv = OUT / "phase3_results.csv"
done = set()
if res_csv.exists():
    d0 = pd.read_csv(res_csv)
    done = set(zip(d0.region, d0.input, d0.test))


def locking(Y, pats, min_ch=4):
    """Per patient: rotation plane = leading singular pair of the all-block mean imaginary coherency
    (beat band); rotation phase psi(t) = angle((u - i v)' analytic(Y)); PLV of psi - 2 pi beat_u."""
    sos = butter(4, BANDS["beat"], btype="band", fs=FS, output="sos")
    from scipy.signal import hilbert
    beat_phase = 2 * np.pi * B.u
    sel = B.sel
    rows = []
    for p in np.unique(pats):
        c = np.flatnonzero(pats == p)
        if len(c) < min_ch:
            continue
        A = hilbert(sosfiltfilt(sos, Y[:, c], axis=0), axis=0)[sel]
        S = A.T @ np.conj(A)
        pw = np.real(np.diag(S))
        U, s, Vt = np.linalg.svd(S.imag / np.sqrt(np.outer(pw, pw)))
        z = A @ (U[:, 0] - 1j * Vt[0])
        e = np.exp(1j * (np.angle(z) - beat_phase[sel]))
        blk = [np.abs(e[B.block == b].mean()) for b in range(B.n_blocks)]
        rows.append(dict(patient=int(p), n_ch=len(c), plv_song=float(np.abs(e.mean())),
                         plv_block_mean=float(np.mean(blk)), sv1=float(s[0])))
    return rows


lock_rows = []
for region, plan in PLAN.items():
    X, meta = load_region(region)
    pats = meta.patient.to_numpy()
    for inp, tests in plan.items():
        Y = X if models[inp] is None else models[inp].residual(X)
        rows = []
        for t in tests:
            if (region, inp, t) in done:
                continue
            rng = np.random.default_rng([2026, 12, 5, sum(map(ord, region)), sum(map(ord, inp)), sum(map(ord, t))])
            if t == "C":
                outc, info = test_c(Y, pats, B)
                lock_rows += [dict(region=region, input=inp, **r) for r in locking(Y, pats)]
            else:
                k = 2 if t == "B_half" else 4
                TA = CB[k].average(Y, OW[k])[None]
                np.savez_compressed(OUT / f"loops_{region}_{inp}_{t}.npz", TA=TA[0].astype(np.float32), patient=pats)
                outc, info = run_rule_fit(TA, offset_draws(TA, rng, DRAWS),
                                          lambda: fourier_draws(Y, pats, CB[k], rng, DRAWS, OW[k]))
            rows.append(dict(region=region, input=inp, test=t, n_ch=X.shape[1], outcome=outc,
                             **{f"{k_}_{i}": v[i] for k_, v in info.items() if isinstance(v, list) for i in (0, 1)}))
            print(f"{region} {inp} {t}: {outc}  " + json.dumps({k_: np.round(v, 4).tolist() for k_, v in info.items()}),
                  flush=True)
        if rows:
            pd.DataFrame(rows).reindex(columns=COLS).to_csv(res_csv, mode="a", header=not res_csv.exists(), index=False)
    del X
if lock_rows:
    pd.DataFrame(lock_rows).to_csv(OUT / "phase3_locking.csv", index=False)

d = pd.read_csv(res_csv).set_index(["region", "input", "test"]).outcome
verdict = {}
for r in ("SMC", "IFG"):
    for t in ("B_half", "B_bar", "C"):
        ring = d.get((r, "trf600", t)) == "ring"
        verdict[f"{r}_{t}"] = bool(ring)
        verdict[f"{r}_{t}_label"] = (None if not ring else "robust to nonlinear sound model"
                                     if d.get((r, "trfx", t)) == "ring" else "not robust to nonlinear sound model")
for t in ("B_half", "B_bar", "C"):
    verdict[f"STG_control_{t}"] = d.get(("STG", "main", t))
(OUT / "phase3_verdict.json").write_text(json.dumps(verdict, indent=1))
print(json.dumps(verdict, indent=1))
