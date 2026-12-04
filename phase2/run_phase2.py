"""Phase 2: the frozen rule on the real (unshuffled) Bellier HFA. Refuses to run unless
phase1/freeze.json exists and every hashed file (this script included) matches it.

Pre-specified (phase1/FROZEN.md):
  Population, per region (STG, SMC, IFG): analyses main, trf600, trfx; 100 offset + 100 Fourier draws;
  2000 sign flips; alpha 0.05 in both halves (Project 1 three-way rule, core.run_rule).
  STG main = positive control (expected 'ring' or 'locked').
  SMC / IFG clock ring  <=>  trf600 == 'ring' (primary; each region reported on its own).
  trfx = reported secondary check: a trf600 ring without a trfx ring is labelled
  'not robust to nonlinear sound model'.
  Descriptive: per patient (>= 4 clean channels in the region), same analyses; population re-run
  without the flagged spike/drift channels (phase1/flagged_channels.csv).
python -I phase2/run_phase2.py
"""
import hashlib
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FREEZE = ROOT / "phase1/freeze.json"
if not FREEZE.exists():
    sys.exit("REFUSED: phase1/freeze.json missing (rule not frozen)")
fz = json.loads(FREEZE.read_text())
bad = [f for f, h in fz["sha256"].items() if hashlib.sha256((ROOT / f).read_bytes()).hexdigest() != h]
if bad:
    sys.exit(f"REFUSED: hash mismatch for {bad}")
print(f"freeze OK ({len(fz['sha256'])} files, frozen {fz['frozen']})", flush=True)

sys.path.insert(0, str(ROOT / "phase1"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from contrasts import TRF  # noqa: E402
from contrasts_ext import TRFX  # noqa: E402
from core import Blocks, fourier_draws, load_region, offset_draws, run_rule  # noqa: E402

DRAWS = 100
OUT = ROOT / "phase2"
B = Blocks()
models = {"main": None, "trf600": TRF(B, 0.6), "trfx": TRFX(B)}
flag = pd.read_csv(ROOT / "phase1/flagged_channels.csv")
flagged = set(zip(flag.patient, flag.ch))
res_csv = OUT / "phase2_results.csv"
done = set()
if res_csv.exists():
    d0 = pd.read_csv(res_csv)
    done = set(zip(d0.region, d0.scope, d0.analysis))


def run(X, pats, region, scope, save=False):
    rows = []
    for a, m in models.items():
        if (region, scope, a) in done:
            continue
        t0 = time.time()
        rng = np.random.default_rng([2026, 12, 3, sum(map(ord, region)), sum(map(ord, scope)), sum(map(ord, a))])
        Y = X if m is None else m.residual(X)
        TA = B.average(Y)[None]
        outc, info = run_rule(TA, offset_draws(TA, rng, DRAWS), lambda: fourier_draws(Y, pats, B, rng, DRAWS))
        if save:
            np.savez_compressed(OUT / f"loops_{region}_{a}.npz", TA=TA[0].astype(np.float32), patient=pats)
        rows.append(dict(region=region, scope=scope, analysis=a, n_ch=X.shape[1], n_pat=len(np.unique(pats)),
                         outcome=outc, **{f"{k}_{i}": v[i] for k, v in info.items() for i in (0, 1)},
                         secs=round(time.time() - t0, 1)))
        print(f"{region} {scope} {a}: {outc}  p_area={info['p_area']} p_off={info['p_dec_off']} "
              f"p_four={info['p_dec_four']}", flush=True)
    if rows:
        pd.DataFrame(rows).to_csv(res_csv, mode="a", header=not res_csv.exists(), index=False)


for region in ("STG", "SMC", "IFG"):
    X, meta = load_region(region)
    pats = meta.patient.to_numpy()
    run(X, pats, region, "population", save=True)
    keep = ~np.array([(p, c) in flagged for p, c in zip(meta.patient, meta.ch)])
    if (~keep).any():
        run(X[:, keep], pats[keep], region, "population_unflagged")
    for p in np.unique(pats):
        c = pats == p
        if c.sum() >= 4:
            run(X[:, c], pats[c], region, f"P{p}")
    del X

d = pd.read_csv(res_csv)
pop = d[d.scope == "population"].set_index(["region", "analysis"]).outcome
verdict = {"STG_positive_control_main": pop.get(("STG", "main"))}
for r in ("SMC", "IFG"):
    ring = pop.get((r, "trf600")) == "ring"
    verdict[f"{r}_clock_ring"] = bool(ring)
    verdict[f"{r}_clock_ring_label"] = (None if not ring else "robust to nonlinear sound model"
                                        if pop.get((r, "trfx")) == "ring" else "not robust to nonlinear sound model")
    verdict[f"{r}_main"] = pop.get((r, "main"))
    verdict[f"{r}_trfx"] = pop.get((r, "trfx"))
(OUT / "phase2_verdict.json").write_text(json.dumps(verdict, indent=1))
print(json.dumps(verdict, indent=1))
