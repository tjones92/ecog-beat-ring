"""Phase 1 sensitivity sweep on substrate (no real beat-phase averages are computed).

python -I phase1/sweep.py REGION [--seeds 20] [--extra-null 80] [--quick]
Per seed: one substrate (each patient's blocks reversed/shifted), then every condition below, each
analysed four ways: main rule, trf300 and trf600 residuals, const (constant-vs-scaled regression).
Seeds >= --seeds up to --seeds + --extra-null run the 'none' condition only (false-positive rate,
adjacent-block check). Results append to phase1/sweep_<REGION>.csv; finished rows are skipped.
"""
import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from contrasts import TRF, const_W  # noqa: E402
from core import Blocks, fourier_draws, load_region, offset_draws, plant, run_rule, substrate  # noqa: E402

CONDS = ([("none", 0.0)] + [("clock_ring", a) for a in (0.01, 0.02, 0.03, 0.05, 0.075, 0.1)]
         + [("clock_line", a) for a in (0.05, 0.1, 0.2)] + [("acoustic", a) for a in (0.05, 0.1, 0.2)]
         + [("mix_ac0.1_ring", 0.05)])
DRAWS = 100

ap = argparse.ArgumentParser()
ap.add_argument("region")
ap.add_argument("--seeds", type=int, default=20)
ap.add_argument("--extra-null", type=int, default=80)
ap.add_argument("--quick", action="store_true")
args = ap.parse_args()
out = Path(__file__).resolve().parent / (f"sweep_{args.region}" + ("_quick" if args.quick else "") + ".csv")
done = set()
if out.exists():
    d = pd.read_csv(out)
    done = set(zip(d.seed, d.kind, d.amp, d.analysis))

B = Blocks()
X, meta = load_region(args.region)
pats = meta.patient.to_numpy()
C = X.shape[1]
trfs = {"trf300": TRF(B, 0.3), "trf600": TRF(B, 0.6)}
Wc = const_W(B)
print(f"{args.region}: {C} ch, {len(np.unique(pats))} patients", flush=True)

seeds = range(1 if args.quick else args.seeds + args.extra_null)
for seed in seeds:
    conds = CONDS if seed < args.seeds else [("none", 0.0)]
    rng = np.random.default_rng([2026, 12, seed, sum(map(ord, args.region))])
    S = substrate(X, pats, B, rng)
    for kind, amp in conds:
        todo = [a for a in ("main", "trf300", "trf600", "const") if (seed, kind, amp, a) not in done]
        if not todo:
            continue
        prng = np.random.default_rng([2026, 12, seed, sum(map(ord, args.region)), sum(map(ord, kind)), int(amp * 1e4)])
        Z = S.copy()
        if kind == "mix_ac0.1_ring":
            Z += plant("acoustic", C, B, 0.1, prng)[0] + plant("clock_ring", C, B, amp, prng)[0]
        elif kind != "none":
            Z += plant(kind, C, B, amp, prng)[0]
        rows = []
        for a in todo:
            t0 = time.time()
            arng = np.random.default_rng([seed, sum(map(ord, a)), int(amp * 1e4), sum(map(ord, kind))])
            if a == "main":
                Y, W = Z, None
            elif a == "const":
                Y, W = Z, Wc
            else:
                Y, W = trfs[a].residual(Z), None
            TA = B.average(Y, W)[None]
            outc, info = run_rule(TA, offset_draws(TA, arng, DRAWS),
                                  lambda: fourier_draws(Y, pats, B, arng, DRAWS, W))
            rows.append(dict(region=args.region, seed=seed, kind=kind, amp=amp, analysis=a, outcome=outc,
                             **{f"{k}_{i}": v[i] for k, v in info.items() for i in (0, 1)},
                             secs=round(time.time() - t0, 1)))
        pd.DataFrame(rows).to_csv(out, mode="a", header=not out.exists(), index=False)
        print(f"seed {seed} {kind} {amp}: " + ", ".join(f"{r['analysis']}={r['outcome']}" for r in rows)
              + f" ({sum(r['secs'] for r in rows):.0f}s)", flush=True)
