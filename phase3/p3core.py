"""Phase 3 core (2026-12-04): cycle-level blocks (test B), the frozen rule with a fit argument and
alpha (test A), the grid-free imaginary-coherency test (test C), and the Phase 3 plants.
Frozen Phase 1 modules are imported, never edited."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "phase1"))
import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from core import BLOCK_BEATS, FIRST_BEAT, FS, N_SAMP, Blocks, _scale_to  # noqa: E402
from p1core_project1 import evaluate, p_value  # noqa: E402

ALPHA = 0.0125          # 0.05 / 4 tests per region (Bonferroni), both halves
DRAWS = 200             # smallest attainable p = 1/201 < ALPHA
SIGNFLIPS = 2000


# --------------------------------------------------------------------------- test B: cycle blocks
class CycleBlocks:
    """Like core.Blocks, but the phase cycle spans `cycle_beats` beats (1 reproduces Blocks).
    Same blocks, samples, halves and ranges, so TRF residuals and Fourier draws carry over."""

    def __init__(self, cycle_beats, bins=24):
        B = Blocks()
        self.__dict__.update(B.__dict__)
        self.cycle_beats, self.bins = cycle_beats, bins
        u = B.u[B.sel]
        c = (u - FIRST_BEAT) / cycle_beats
        cyc = np.floor(c).astype(int)
        self.bin = np.minimum(((c - cyc) * bins).astype(int), bins - 1)
        count = np.zeros((cyc.max() + 1, bins))
        np.add.at(count, (cyc, self.bin), 1)
        if (count == 0).any():
            raise ValueError("empty phase bin")
        cpb = BLOCK_BEATS // cycle_beats
        w = 1.0 / (cpb * count[cyc, self.bin])
        rows = self.block * bins + self.bin
        self.W = sp.csr_matrix((w, (rows, np.arange(len(self.sel)))), shape=(self.n_blocks * bins, len(self.sel)))
        self.uc = np.where(B.u >= 0, (B.u - FIRST_BEAT) / cycle_beats, -1.0)

    def average(self, X, W=None):
        W = self.W if W is None else W
        return np.asarray(W @ X[self.sel]).reshape(self.n_blocks, self.bins, -1)


def odd_W(blocks):
    """Keep only odd harmonics of the cycle: y(bin) = (x(bin) - x(bin + bins/2)) / 2. Removes every
    component that repeats at half the cycle (for the bar: half-bar and beat; for the half-bar: beat)."""
    nb, bins = blocks.n_blocks, blocks.bins
    r = np.arange(nb * bins)
    perm = (r // bins) * bins + (r % bins + bins // 2) % bins
    return (0.5 * (blocks.W - blocks.W[perm])).tocsr()


# --------------------------------------------------------------------------- tests A and B: rule
def run_rule_fit(TA, TA_off, TA_four, fit="pca", alpha=ALPHA, signflips=SIGNFLIPS):
    """core.run_rule with a plane-fit argument ('pca' | 'jpca') and alpha. Same evaluate()."""
    n_b = TA.shape[1]
    w, half, grp = np.ones(n_b), np.arange(n_b) % 2, np.zeros(n_b, int)
    obs = evaluate(TA, w, half, grp, fit, signflips)
    off = evaluate(TA_off, w, half, grp, fit, 1)
    p_dec_off = p_value(obs["decoding"][0], off["decoding"])
    if callable(TA_four) and not np.all(p_dec_off <= alpha):
        p_dec_four = np.full(2, np.nan)
    else:
        four = evaluate(TA_four() if callable(TA_four) else TA_four, w, half, grp, fit, 1)
        p_dec_four = p_value(obs["decoding"][0], four["decoding"])
    p_area = obs["area_signflip_p"][0]
    locked = bool(np.all(p_dec_off <= alpha) and np.all(np.nan_to_num(p_dec_four, nan=1.0) <= alpha))
    ring = locked and bool(np.all(p_area <= alpha))
    return ("ring" if ring else "locked" if locked else "none"), dict(
        p_area=p_area.tolist(), p_dec_off=p_dec_off.tolist(), p_dec_four=p_dec_four.tolist(),
        decoding=obs["decoding"][0].tolist(), area=obs["area"][0].tolist())


# --------------------------------------------------------------------------- test C: grid-free
BANDS = {"beat": (1.40, 1.95), "low": (1.00, 1.30), "high": (2.20, 2.80)}


def _block_spectra(Y, blocks, band):
    """Per block: Hann-windowed rfft of Y in the band -> list of (n_freq, C) complex arrays."""
    out = []
    for a, b in blocks.ranges:
        n = b - a
        f = np.fft.rfftfreq(n, 1 / FS)
        k = (f >= band[0]) & (f <= band[1])
        out.append(np.fft.rfft(Y[a:b] * np.hanning(n)[:, None], axis=0)[k])
    return out


def c_terms(Y, patients, blocks, band, min_ch=4):
    """Held-out imaginary-coherency terms. Returns T (2, n_blocks): T[d, b] = sum over patients of
    u' Im(C_b) v, with (u, v) the leading singular pair of the mean Im(C) over blocks of half d;
    NaN on half d's own blocks."""
    spec = _block_spectra(Y, blocks, band)
    T = np.zeros((2, blocks.n_blocks))
    for p in np.unique(patients):
        c = np.flatnonzero(patients == p)
        if len(c) < min_ch:
            continue
        S = np.stack([s[:, c].T @ np.conj(s[:, c]) for s in spec])          # (blocks, c, c)
        for d in (0, 1):
            tr = blocks.half == d
            pw = np.real(np.einsum("bii->bi", S[tr])).mean(0)
            im = S.imag / np.sqrt(np.outer(pw, pw))[None]
            U, s, Vt = np.linalg.svd(im[tr].mean(0))
            T[d] += np.einsum("i,bij,j->b", U[:, 0], im, Vt[0])
    for d in (0, 1):
        T[d, blocks.half == d] = np.nan
    return T


def _signflip_p(x, rng_key, signflips=SIGNFLIPS):
    x = x[~np.isnan(x)]
    flips = np.random.default_rng(rng_key).choice([-1.0, 1.0], size=(signflips, len(x)))
    stat, null = x.mean(), (flips * x).mean(1)
    return float((1 + np.sum(null >= stat)) / (1 + signflips))


def test_c(Y, patients, blocks, alpha=ALPHA):
    """Outcome 'ring' (beat band passes AND beats the flanking bands, both halves), 'beatband_only',
    or 'none'."""
    T = {k: c_terms(Y, patients, blocks, b) for k, b in BANDS.items()}
    p_beat = [_signflip_p(T["beat"][d], [7301, d]) for d in (0, 1)]
    diff = T["beat"] - (T["low"] + T["high"]) / 2
    p_spec = [_signflip_p(diff[d], [7302, d]) for d in (0, 1)]
    beat = all(p <= alpha for p in p_beat)
    spec = all(p <= alpha for p in p_spec)
    outc = "ring" if beat and spec else "beatband_only" if beat else "none"
    return outc, dict(p_beat=p_beat, p_spec=p_spec, stat_beat=np.nanmean(T["beat"], 1).tolist(),
                      stat_low=np.nanmean(T["low"], 1).tolist(), stat_high=np.nanmean(T["high"], 1).tolist())


# --------------------------------------------------------------------------- plants
def _inv(n_ch, rng, frac=0.25):
    k = max(2, int(round(frac * n_ch)))
    return rng.choice(n_ch, k, replace=False), np.abs(rng.normal(1, 0.3, k))


def cycle_ring(n_ch, cblocks, amp, rng, inv=None, gain=None, line=False):
    """Clock ring (or line) at 1 cycle per cblocks.cycle_beats beats, scaled on cblocks."""
    if inv is None:
        inv, gain = _inv(n_ch, rng)
    uc = cblocks.uc
    ok = uc >= 0
    sig = np.zeros((N_SAMP, n_ch))
    if line:
        phi = np.full(len(inv), rng.uniform(0, 2 * np.pi))
        gain = gain * rng.choice([-1, 1], len(inv))
    else:
        phi = rng.uniform(0, 2 * np.pi, len(inv))
    sig[np.ix_(ok, inv)] = gain * np.cos(2 * np.pi * uc[ok, None] + phi)
    return _scale_to(sig, cblocks, amp, inv)


def buried_ring(n_ch, blocks, amp, line_mult, rng):
    """Beat-level clock ring at amp plus a clock line at line_mult*amp on the SAME channels."""
    inv, gain = _inv(n_ch, rng)
    return (cycle_ring(n_ch, blocks, amp, rng, inv, gain)
            + cycle_ring(n_ch, blocks, line_mult * amp, rng, inv, np.abs(rng.normal(1, 0.3, len(inv))), line=True))


# Phase diffusion for the drifting clock: chosen so the mean resultant length of exp(i*theta) within
# a 2-bar block (~4.8 s) is about 0.5 (computed once, deterministic).
def _drift_rate():
    rng = np.random.default_rng(20261204)
    n = int(4.8 * FS)
    best = None
    for s2 in np.linspace(0.05, 3.0, 60):                       # rad^2 / s
        th = np.cumsum(rng.normal(0, np.sqrt(s2 / FS), (400, n)), axis=1)
        r = np.abs(np.exp(1j * th).mean(1)).mean()
        if best is None or abs(r - 0.5) < abs(best[1] - 0.5):
            best = (s2, r)
    return best[0]


DRIFT_S2 = _drift_rate()


def drifting_ring(n_ch, blocks, amp, rng, patients):
    """Beat-rate ring whose phase random-walks, independently per patient. Amplitude: the scale
    factor of the same ring without drift (so amp means the same thing as for the stationary ring)."""
    inv, gain = _inv(n_ch, rng)
    phi = rng.uniform(0, 2 * np.pi, len(inv))
    u = blocks.u
    ok = u >= 0
    base = np.zeros((N_SAMP, n_ch))
    base[np.ix_(ok, inv)] = gain * np.cos(2 * np.pi * u[ok, None] + phi)
    scale = np.sqrt(np.sum(_scale_to(base, blocks, amp, inv) ** 2) / np.sum(base ** 2))
    theta = {p: np.cumsum(rng.normal(0, np.sqrt(DRIFT_S2 / FS), N_SAMP)) for p in np.unique(patients)}
    sig = np.zeros((N_SAMP, n_ch))
    for j, c in enumerate(inv):
        sig[ok, c] = gain[j] * np.cos(2 * np.pi * u[ok] + phi[j] + theta[patients[c]][ok])
    return scale * sig


def flank_osc(n_ch, blocks, amp, rng, freq=1.15):
    """Ring at a fixed non-beat frequency (intrinsic-oscillation stand-in), per-channel RMS matched
    to a stationary beat ring of the same amp and gains."""
    inv, gain = _inv(n_ch, rng)
    phi = rng.uniform(0, 2 * np.pi, len(inv))
    u = blocks.u
    ok = u >= 0
    base = np.zeros((N_SAMP, n_ch))
    base[np.ix_(ok, inv)] = gain * np.cos(2 * np.pi * u[ok, None] + phi)
    scale = np.sqrt(np.sum(_scale_to(base, blocks, amp, inv) ** 2) / np.sum(base ** 2))
    t = np.arange(N_SAMP) / FS
    sig = np.zeros((N_SAMP, n_ch))
    sig[np.ix_(ok, inv)] = gain * np.cos(2 * np.pi * freq * t[ok, None] + phi)
    return scale * sig
