"""Phase 1 follow-up: do NONLINEAR acoustic responses leak through the TRF600 residual?

The sweep's planted acoustic wave was a linear filter of the onset envelope, which is itself a TRF
feature, so its removal was the TRF's best case. Here the planted response is a nonlinear function of
the stimulus, outside the TRF's model class. Each kind feeds per-channel latency kernels (50-250 ms,
Gaussian SD 40 ms, as in core.plant) on a random 25% of channels:
  adapt     divisive adaptation: drive = e / (1 + 2 h / mean(h)), h = causal exponential average of
            the past onset envelope (tau 0.6 s, current sample excluded). Repeated notes shrink.
  spectral  each channel tuned to its own band: rectified flux of 3 adjacent stim32 log-bands
            (random centre per channel), not the broadband onset the TRF sees.
  saturate  compressive: drive = tanh(e / c), c = median of the positive onset envelope.
Amplitude 0.2 channel SD (the strongest level of the sweep; leakage grows with amplitude).
Analyses: main rule and trf600. 10 seeds per kind and region. Pre-stated reading:
  leak = TRF600 outcome 'ring' (also reported: 'locked').
  0/60 pooled -> leakage < 5% (95% bound); any kind with >= 3/10 leaking -> TRF needs nonlinear features.
python -I phase1/nonlinear_check.py REGION
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.io as sio  # noqa: E402
from contrasts import TRF  # noqa: E402
from core import (FS, N_SAMP, RAW, Blocks, _scale_to, fourier_draws, load_region, offset_draws,  # noqa: E402
                  onset_envelope, run_rule, substrate)

KINDS = ("adapt", "spectral", "saturate")
AMP, SEEDS, DRAWS = 0.2, 10, 100

e = np.maximum(onset_envelope(), 0)
L = np.log(sio.loadmat(RAW / "thewall1_stim32.mat", squeeze_me=True)["stim32"] + 1e-3)
band_flux = np.r_[np.zeros((1, L.shape[1])), np.maximum(np.diff(L, axis=0), 0)]


def drive_adapt():
    a = np.exp(-1 / (0.6 * FS))
    h = np.zeros(N_SAMP)
    for i in range(1, N_SAMP):
        h[i] = a * h[i - 1] + (1 - a) * e[i - 1]
    return e / (1 + 2 * h / h.mean())


DRIVES = {"adapt": drive_adapt(), "saturate": np.tanh(e / np.median(e[e > 0]))}


def plant_nl(kind, n_ch, blocks, amp, rng, frac=0.25):
    k = max(2, int(round(frac * n_ch)))
    inv = rng.choice(n_ch, k, replace=False)
    gain = np.abs(rng.normal(1, 0.3, k))
    lag = rng.uniform(0.05, 0.25, k)
    tt = np.arange(0, 0.6, 1 / FS)
    sig = np.zeros((N_SAMP, n_ch))
    for j, c in enumerate(inv):
        if kind == "spectral":
            m = rng.integers(1, L.shape[1] - 1)
            d = band_flux[:, m - 1:m + 2].sum(1)
        else:
            d = DRIVES[kind]
        kern = np.exp(-0.5 * ((tt - lag[j]) / 0.04) ** 2)
        sig[:, c] = gain[j] * np.convolve(d, kern)[:N_SAMP]
    sig -= sig.mean(0)
    return _scale_to(sig, blocks, amp, inv)


region = sys.argv[1]
out = Path(__file__).resolve().parent / f"nonlinear_{region}.csv"
done = set()
if out.exists():
    d0 = pd.read_csv(out)
    done = set(zip(d0.seed, d0.kind, d0.analysis))
B = Blocks()
X, meta = load_region(region)
pats = meta.patient.to_numpy()
C = X.shape[1]
trf = TRF(B, 0.6)
print(f"{region}: {C} ch", flush=True)
for seed in range(SEEDS):
    rng = np.random.default_rng([2026, 12, 2, seed, sum(map(ord, region))])
    S = substrate(X, pats, B, rng)
    for kind in KINDS:
        todo = [a for a in ("main", "trf600") if (seed, kind, a) not in done]
        if not todo:
            continue
        prng = np.random.default_rng([2026, 12, 2, seed, sum(map(ord, region)), sum(map(ord, kind))])
        Z = S + plant_nl(kind, C, B, AMP, prng)
        rows = []
        for a in todo:
            t0 = time.time()
            arng = np.random.default_rng([seed, sum(map(ord, a)), sum(map(ord, kind)), 7])
            Y = Z if a == "main" else trf.residual(Z)
            TA = B.average(Y)[None]
            outc, info = run_rule(TA, offset_draws(TA, arng, DRAWS), lambda: fourier_draws(Y, pats, B, arng, DRAWS))
            rows.append(dict(region=region, seed=seed, kind=kind, amp=AMP, analysis=a, outcome=outc,
                             **{f"{k}_{i}": v[i] for k, v in info.items() for i in (0, 1)},
                             secs=round(time.time() - t0, 1)))
        pd.DataFrame(rows).to_csv(out, mode="a", header=not out.exists(), index=False)
        print(f"seed {seed} {kind}: " + ", ".join(f"{r['analysis']}={r['outcome']}" for r in rows), flush=True)
