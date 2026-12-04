"""Phase 1 follow-up 2 (2026-12-03): validate trfx as a pre-specified robustness check beside TRF600.

Substrate as in the sweep; 10 seeds; regions SMC and IFG; analyses trf600 and trfx (contrasts_ext.py).
Conditions per seed:
  none                                    false positives
  adapt / spectral / saturate @ 0.2, 0.5  nonlinear acoustic leakage (plant_nl)
  clock_ring @ 0.05, 0.075                clock sensitivity
  mix_ac0.1_ring0.05                      linear acoustic 0.1 + clock ring 0.05 (as in the sweep)
  mix_adapt0.2_ring0.075                  nonlinear (adapt) acoustic 0.2 + clock ring 0.075

READING RULE (stated before the run; counts pooled over SMC and IFG):
  R1 false positives: trfx 'ring' on none <= 1/20.
  R2 nonlinear leakage: trfx 'ring' <= 1/60 at 0.2 SD and <= 3/60 at 0.5 SD (kinds pooled).
  R3 sensitivity: trfx 'ring' on clock_ring 0.075 >= 8/10 in EACH region;
                  on mix_ac0.1_ring0.05 >= 10/20; on mix_adapt0.2_ring0.075 >= 10/20.
  All of R1-R3 pass -> freeze, with the Phase 2 claim rule: an SMC/IFG 'clock ring' requires
  'ring' under BOTH trf600 and trfx. Any fails -> do not freeze; report.
  Also reported (descriptive, not part of the rule): 'locked' counts; leftover = area p <= 0.05
  in both halves, against 'none'; trf600 at 0.5 SD.
python -I phase1/ext_check.py REGION
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from contrasts import TRF  # noqa: E402
from contrasts_ext import TRFX, plant_nl  # noqa: E402
from core import Blocks, fourier_draws, load_region, offset_draws, plant, run_rule, substrate  # noqa: E402

SEEDS, DRAWS = 10, 100
CONDS = ([("none", 0.0)] + [(k, a) for a in (0.2, 0.5) for k in ("adapt", "spectral", "saturate")]
         + [("clock_ring", 0.05), ("clock_ring", 0.075), ("mix_ac0.1_ring0.05", 0.05), ("mix_adapt0.2_ring0.075", 0.075)])

region = sys.argv[1]
out = Path(__file__).resolve().parent / f"extcheck_{region}.csv"
done = set()
if out.exists():
    d0 = pd.read_csv(out)
    done = set(zip(d0.seed, d0.kind, d0.amp, d0.analysis))
B = Blocks()
X, meta = load_region(region)
pats = meta.patient.to_numpy()
C = X.shape[1]
models = {"trf600": TRF(B, 0.6), "trfx": TRFX(B)}
print(f"{region}: {C} ch", flush=True)
for seed in range(SEEDS):
    rng = np.random.default_rng([2026, 12, 3, seed, sum(map(ord, region))])
    S = substrate(X, pats, B, rng)
    for kind, amp in CONDS:
        todo = [a for a in models if (seed, kind, amp, a) not in done]
        if not todo:
            continue
        prng = np.random.default_rng([2026, 12, 3, seed, sum(map(ord, region)), sum(map(ord, kind)), int(amp * 1e4)])
        Z = S.copy()
        if kind == "mix_ac0.1_ring0.05":
            Z += plant("acoustic", C, B, 0.1, prng)[0] + plant("clock_ring", C, B, 0.05, prng)[0]
        elif kind == "mix_adapt0.2_ring0.075":
            Z += plant_nl("adapt", C, B, 0.2, prng) + plant("clock_ring", C, B, 0.075, prng)[0]
        elif kind == "clock_ring":
            Z += plant(kind, C, B, amp, prng)[0]
        elif kind != "none":
            Z += plant_nl(kind, C, B, amp, prng)
        rows = []
        for a in todo:
            t0 = time.time()
            arng = np.random.default_rng([seed, sum(map(ord, a)), sum(map(ord, kind)), int(amp * 1e4), 11])
            Y = models[a].residual(Z)
            TA = B.average(Y)[None]
            outc, info = run_rule(TA, offset_draws(TA, arng, DRAWS), lambda: fourier_draws(Y, pats, B, arng, DRAWS))
            rows.append(dict(region=region, seed=seed, kind=kind, amp=amp, analysis=a, outcome=outc,
                             **{f"{k}_{i}": v[i] for k, v in info.items() for i in (0, 1)},
                             secs=round(time.time() - t0, 1)))
        pd.DataFrame(rows).to_csv(out, mode="a", header=not out.exists(), index=False)
        print(f"seed {seed} {kind} {amp}: " + ", ".join(f"{r['analysis']}={r['outcome']}" for r in rows), flush=True)
