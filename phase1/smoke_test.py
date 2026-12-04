"""Smoke test of the Phase 1 chain on substrate only (no real beat-phase averages computed).
python -I phase1/smoke_test.py REGION"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
from core import Blocks, fourier_draws, load_region, offset_draws, plant, run_rule, substrate  # noqa: E402

region = sys.argv[1] if len(sys.argv) > 1 else "SMC"
B = Blocks()
X, meta = load_region(region, min_ch=1)
pats = meta.patient.to_numpy()
print(f"{region}: {X.shape[1]} ch, {len(np.unique(pats))} patients, {B.n_blocks} blocks")
conds = [("none", 0)] + [("clock_ring", a) for a in (0.02, 0.05, 0.1)] + [("clock_line", 0.1), ("acoustic", 0.1)]
for seed in range(2):
    rng = np.random.default_rng([7, seed])
    S = substrate(X, pats, B, rng)
    for kind, amp in conds:
        t0 = time.time()
        Z = S.copy()
        if kind != "none":
            sig, _ = plant(kind, X.shape[1], B, amp, rng)
            Z += sig
        TA = B.average(Z)[None]
        off = offset_draws(TA, rng, 100)
        four = lambda: fourier_draws(Z, pats, B, rng, 100)  # noqa: E731
        out, info = run_rule(TA, off, four)
        print(f"seed {seed} {kind:10s} {amp:5.2f} -> {out:6s} area_p {np.round(info['p_area'],3)} "
              f"dec_off {np.round(info['p_dec_off'],3)} dec_four {np.round(info['p_dec_four'],3)} "
              f"dec {np.round(info['decoding'],2)} ({time.time()-t0:.0f}s)", flush=True)
