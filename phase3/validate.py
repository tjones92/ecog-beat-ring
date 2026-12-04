"""Phase 3 blind validation on substrate (no real beat-phase averages or coherencies computed).

python -I phase3/validate.py REGION [--seeds 20] [--extra-null 80] [--quick]

Tests (all on the TRF600 residual; alpha 0.0125 in both halves, 200 null draws):
  A_jpca  frozen rule, beat cycle, plane = Project 1 plane_jpca (top 6 PCs)
  A_pca   frozen rule, beat cycle, PCA plane (comparison only)
  B_half  frozen rule, 2-beat cycle, odd harmonics only (beat-level part removed), PCA plane
  B_bar   frozen rule, 4-beat cycle, odd harmonics only (half-bar and beat parts removed), PCA plane
  C       grid-free held-out imaginary coherency, 1.40-1.95 Hz, beat band must also exceed flanks
  grid    the FROZEN Phase 2 rule (core.run_rule, alpha 0.05) - drifting-clock plants only

PASS/FAIL CHECKS, stated before the run (per region unless pooled is stated):
  F1 false positives: 'ring' on none <= 1/100 for each of A_jpca, B_half, B_bar, C.
  F2 test A: buried ring (beat ring 0.075 + line 0.225 on the same channels): A_jpca ring >= 14/20;
     line alone 0.225: A_jpca ring <= 1/20.
  F3 test B: half-bar ring 0.1 -> B_half ring >= 16/20; bar ring 0.1 -> B_bar ring >= 16/20;
     beat ring 0.1 -> B_half and B_bar ring <= 1/20 each.
  F4 test C (amended 2026-12-04 after the 1-seed smoke run on substrate, before the full run: C found
     nothing at 0.1 on real HFA, so amplitudes 0.2 and 0.3 were added for the C plants):
     drifting ring 0.3 -> C ring >= 14/20; stationary beat ring 0.3 -> C ring >= 14/20;
     line 0.225 -> C ring <= 1/20; flank oscillation (1.15 Hz) 0.3 -> C ring <= 1/20.
     C's detection limit (80% amplitude for the drifting ring) is reported either way.
  F5 acoustic leakage, pooled over SMC+IFG and the two kinds (linear acoustic 0.2, adapt 0.2):
     'ring' <= 2/80 for each of A_jpca, B_half, B_bar, C.
  A test that fails any of its checks is dropped or redesigned before the freeze, not patched.
  Descriptive: 80%-detection amplitudes (rings at 0.05/0.075/0.1); A_pca on the buried ring;
  the frozen grid rule on the drifting ring.
"""
import argparse
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from p3core import (DRAWS, CycleBlocks, buried_ring, cycle_ring, drifting_ring, flank_osc,  # noqa: E402
                    odd_W, run_rule_fit, test_c)
from contrasts import TRF  # noqa: E402
from contrasts_ext import plant_nl  # noqa: E402
from core import fourier_draws, load_region, offset_draws, plant, run_rule, substrate  # noqa: E402

AMPS = (0.05, 0.075, 0.1)
CONDS = ([("none", 0.0, ("A_jpca", "A_pca", "B_half", "B_bar", "C"))]
         + [("ring", a, ("A_jpca", "A_pca", "C") + (("B_half", "B_bar") if a == 0.1 else ())) for a in AMPS]
         + [("buried", 0.075, ("A_jpca", "A_pca", "C")), ("line", 0.225, ("A_jpca", "A_pca", "C"))]
         + [("halfbar_ring", a, ("B_half",)) for a in AMPS] + [("bar_ring", a, ("B_bar",)) for a in AMPS]
         + [("drift", a, ("C", "grid")) for a in AMPS + (0.2, 0.3)] + [("flank", a, ("C",)) for a in (0.1, 0.3)]
         + [("ring", a, ("C",)) for a in (0.2, 0.3)]
         + [(k, 0.2, ("A_jpca", "B_half", "B_bar", "C")) for k in ("acoustic", "adapt")])
NULL_TESTS = ("A_jpca", "B_half", "B_bar", "C")
COLS = (["region", "seed", "kind", "amp", "test", "outcome"]
        + [f"{k}_{i}" for k in ("p_area", "p_dec_off", "p_dec_four", "decoding", "area", "p_beat", "p_spec",
                                "stat_beat", "stat_low", "stat_high") for i in (0, 1)] + ["secs"])

ap = argparse.ArgumentParser()
ap.add_argument("region")
ap.add_argument("--seeds", type=int, default=20)
ap.add_argument("--extra-null", type=int, default=80)
ap.add_argument("--quick", action="store_true")
args = ap.parse_args()
out = HERE / (f"validate_{args.region}" + ("_quick" if args.quick else "") + ".csv")
done = set()
if out.exists():
    d0 = pd.read_csv(out)
    done = set(zip(d0.seed, d0.kind, d0.amp, d0.test))

CB = {1: CycleBlocks(1), 2: CycleBlocks(2), 4: CycleBlocks(4)}
B = CB[1]
OW = {2: odd_W(CB[2]), 4: odd_W(CB[4])}
X, meta = load_region(args.region)
pats = meta.patient.to_numpy()
C = X.shape[1]
trf = TRF(B, 0.6)
print(f"{args.region}: {C} ch; drift rate {__import__('p3core').DRIFT_S2:.3f} rad^2/s", flush=True)


def planted(kind, amp, rng):
    if kind == "none":
        return 0.0
    if kind == "ring":
        return cycle_ring(C, B, amp, rng)
    if kind == "line":
        return cycle_ring(C, B, amp, rng, line=True)
    if kind == "buried":
        return buried_ring(C, B, amp, 3.0, rng)
    if kind == "halfbar_ring":
        return cycle_ring(C, CB[2], amp, rng)
    if kind == "bar_ring":
        return cycle_ring(C, CB[4], amp, rng)
    if kind == "drift":
        return drifting_ring(C, B, amp, rng, pats)
    if kind == "flank":
        return flank_osc(C, B, amp, rng)
    if kind == "acoustic":
        return plant("acoustic", C, B, amp, rng)[0]
    if kind == "adapt":
        return plant_nl("adapt", C, B, amp, rng)
    raise ValueError(kind)


def run_test(t, Y, rng):
    if t == "C":
        return test_c(Y, pats, B)
    if t == "grid":
        TA = B.average(Y)[None]
        return run_rule(TA, offset_draws(TA, rng, 100), lambda: fourier_draws(Y, pats, B, rng, 100))
    if t in ("A_jpca", "A_pca"):
        cb, W, fit = B, None, t[2:]
    else:
        k = 2 if t == "B_half" else 4
        cb, W, fit = CB[k], OW[k], "pca"
    TA = cb.average(Y, W)[None]
    return run_rule_fit(TA, offset_draws(TA, rng, DRAWS), lambda: fourier_draws(Y, pats, cb, rng, DRAWS, W), fit=fit)


seeds = range(1 if args.quick else args.seeds + args.extra_null)
for seed in seeds:
    conds = CONDS if seed < args.seeds else [("none", 0.0, NULL_TESTS)]
    rng = np.random.default_rng([2026, 12, 4, seed, sum(map(ord, args.region))])
    S = substrate(X, pats, B, rng)
    for kind, amp, tests in conds:
        todo = [t for t in tests if (seed, kind, amp, t) not in done]
        if not todo:
            continue
        t0 = time.time()
        prng = np.random.default_rng([2026, 12, 4, seed, sum(map(ord, args.region)), sum(map(ord, kind)), int(amp * 1e4)])
        Y = trf.residual(S + planted(kind, amp, prng))
        rows = []
        for t in todo:
            t1 = time.time()
            arng = np.random.default_rng([seed, sum(map(ord, t)), sum(map(ord, kind)), int(amp * 1e4), 12])
            outc, info = run_test(t, Y, arng)
            rows.append(dict(region=args.region, seed=seed, kind=kind, amp=amp, test=t, outcome=outc,
                             **{f"{k}_{i}": v[i] for k, v in info.items() if isinstance(v, list) for i in (0, 1)},
                             secs=round(time.time() - t1, 1)))
        pd.DataFrame(rows).reindex(columns=COLS).to_csv(out, mode="a", header=not out.exists(), index=False)
        print(f"seed {seed} {kind} {amp}: " + ", ".join(f"{r['test']}={r['outcome']}" for r in rows)
              + f" ({time.time() - t0:.0f}s)", flush=True)
