"""Project 2 core: blocks, region loading, substrate, nulls and planted signals for the Bellier HFA.

Loop measures, the PCA plane and the sign-flip area test come unchanged from Project 1
(p1core_project1.py = openmiir experiment_5b/phase1_core.py, SHA-256 4869f32f...).
Here 'trials' are 2-bar blocks of the single listen.

Data layout: per-block beat-phase averages TA (draws, blocks, bins, channels), in units of each
channel's SD (computed on the artifact-cleaned real HFA, before any shuffling or planting).
"""
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp

from p1core_project1 import BINS, evaluate, offset_draws, p_value  # noqa: F401

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/bellier"
FS, N_SAMP = 100, 19072
FIRST_BEAT, BOUNDARY_BEAT = 2, 314          # cycles 2..313 analysed; 314 closes the last cycle
BLOCK_BEATS = 8                              # 2 bars (Phase 0 rule)


# --------------------------------------------------------------------------- beat grid and blocks
class Blocks:
    """Sample -> (block, bin) assignment on the hand beat grid, and per-block beat-phase averaging.
    Average = mean over the block's beats of per-beat bin means (Project 1 convention)."""

    def __init__(self, block_beats=BLOCK_BEATS, bins=BINS):
        g = pd.read_csv(ROOT / "phase0/bellier_beatgrid.csv")
        self.tb = g.time_s.to_numpy()
        self.t = np.arange(N_SAMP) / FS
        self.u = np.interp(self.t, self.tb, np.arange(len(self.tb)), left=-1, right=-1)
        self.bins, self.block_beats = bins, block_beats
        n_cycles = BOUNDARY_BEAT - FIRST_BEAT
        self.n_blocks = n_cycles // block_beats
        last = FIRST_BEAT + self.n_blocks * block_beats
        self.sel = np.flatnonzero((self.u >= FIRST_BEAT) & (self.u < last))
        u = self.u[self.sel]
        beat = np.floor(u).astype(int)
        self.bin = np.minimum(((u - beat) * bins).astype(int), bins - 1)
        self.block = (beat - FIRST_BEAT) // block_beats
        count = np.zeros((len(self.tb), bins))
        np.add.at(count, (beat, self.bin), 1)
        if (count[FIRST_BEAT:last] == 0).any():
            raise ValueError("empty phase bin")
        w = 1.0 / (block_beats * count[beat, self.bin])
        rows = self.block * bins + self.bin
        self.W = sp.csr_matrix((w, (rows, np.arange(len(self.sel)))), shape=(self.n_blocks * bins, len(self.sel)))
        # contiguous sample range of each block (for shuffling / surrogates)
        self.ranges = [(self.sel[self.block == b][0], self.sel[self.block == b][-1] + 1) for b in range(self.n_blocks)]
        self.half = np.arange(self.n_blocks) % 2

    def average(self, X, W=None):
        """X (N_SAMP, C) -> (blocks, bins, C). W: alternative weight matrix with the layout of self.W."""
        W = self.W if W is None else W
        return np.asarray(W @ X[self.sel]).reshape(self.n_blocks, self.bins, -1)


# --------------------------------------------------------------------------- data
def region_of(label):
    import re
    lab = re.sub(r"^ctx-[lr]h-", "", label)
    if lab in ("superiortemporal", "transversetemporal"):
        return "STG"
    if lab in ("precentral", "postcentral"):
        return "SMC"
    if lab in ("parsopercularis", "parstriangularis", "parsorbitalis"):
        return "IFG"
    if lab in ("paracentral", "caudalanteriorcingulate", "posteriorcingulate", "precuneus", "medialorbitofrontal"):
        return "medial"
    return "other"


def load_region(region, min_ch=1, exclude=()):
    """Clean channels of a region, all patients with >= min_ch of them.
    Artifact-masked samples -> channel median. Returns X (N_SAMP, C) float64 in SD units, meta DataFrame.
    exclude: iterable of (patient, ch) to drop."""
    ch = pd.read_csv(ROOT / "phase0/bellier_hfa_channels.csv")
    ch = ch[ch.clean & (ch.label.map(region_of) == region)]
    ch = ch[~ch.apply(lambda r: (r.patient, r.ch) in set(exclude), axis=1)] if len(exclude) else ch
    keep = ch.groupby("patient").size()
    ch = ch[ch.patient.isin(keep[keep >= min_ch].index)]
    cols, meta = [], []
    for p, grp in ch.groupby("patient"):
        d = sio.loadmat(RAW / f"P{p}_HFA_data.mat", variable_names=["ecog", "artifacts"])
        X, A = d["ecog"], d["artifacts"].astype(bool)
        for _, r in grp.iterrows():
            x = X[:, r.ch - 1].astype(float)
            a = A[:, r.ch - 1]
            x[a] = np.median(x[~a]) if (~a).any() else 0.0
            x = (x - x.mean()) / x.std()
            cols.append(x)
            meta.append(dict(patient=int(p), ch=int(r.ch), label=r.label, x=r.x, y=r.y, z=r.z))
        del d, X, A
    return np.column_stack(cols), pd.DataFrame(meta)


# --------------------------------------------------------------------------- substrate and nulls
def substrate(X, patients, blocks, rng):
    """Each patient's blocks independently time-reversed (p=1/2) and circularly shifted; same
    operation on all of a patient's channels. Samples outside the analysed blocks are untouched."""
    Y = X.copy()
    pats = np.unique(patients)
    for p in pats:
        c = np.flatnonzero(patients == p)
        for a, b in blocks.ranges:
            seg = X[a:b][:, c]
            if rng.random() < 0.5:
                seg = seg[::-1]
            Y[a:b, c] = np.roll(seg, rng.integers(b - a), axis=0)
    return Y


def fourier_draws(X, patients, blocks, rng, draws, W=None):
    """Decoding null: each block of each patient phase-randomized (same phases on all of that
    patient's channels, independent across patients and blocks); returns (draws, blocks, bins, C).
    W: alternative weight matrix with the layout of blocks.W."""
    W = blocks.W if W is None else W
    C = X.shape[1]
    out = np.zeros((draws, blocks.n_blocks, blocks.bins, C))
    _, pidx = np.unique(patients, return_inverse=True)
    n_p = pidx.max() + 1
    for bi, (a, b) in enumerate(blocks.ranges):
        n = b - a
        cols = np.flatnonzero((blocks.sel >= a) & (blocks.sel < b))
        assert np.all(blocks.block[cols] == bi) and len(cols) == n
        Wb = W[bi * blocks.bins:(bi + 1) * blocks.bins][:, cols].toarray()          # (bins, n)
        # W @ irfft(F) == Re(Kf @ F)  (Project 1 identity)
        cf = np.full(n // 2 + 1, 2.0)
        cf[0] = 1
        if n % 2 == 0:
            cf[-1] = 1
        Kf = (cf / n) * np.conj(np.fft.rfft(Wb, axis=1))          # (bins, freqs)
        F = np.fft.rfft(X[a:b], axis=0)                           # (freqs, C)
        ph = rng.uniform(0, 2 * np.pi, (draws, F.shape[0], n_p))
        ph[:, 0] = 0.0
        E = np.exp(1j * ph)
        if n % 2 == 0:
            E[:, -1] = np.sign(np.cos(ph[:, -1]))                  # Nyquist stays real
        for p in range(n_p):
            c = np.flatnonzero(pidx == p)
            KE = (Kf[None] * E[:, None, :, p]).reshape(draws * blocks.bins, -1)   # phases moved onto Kf
            out[:, bi][..., c] = np.real(KE @ F[:, c]).reshape(draws, blocks.bins, len(c))
    return out


# --------------------------------------------------------------------------- planted signals
def onset_envelope():
    """stim32 log-spectral flux, half-wave rectified, z-scored (same as acoustic_levers.py)."""
    S = sio.loadmat(RAW / "thewall1_stim32.mat", squeeze_me=True)["stim32"]
    L = np.log(S + 1e-3)
    f = np.r_[0, np.maximum(np.diff(L, axis=0), 0).sum(1)]
    return (f - f.mean()) / f.std()


def _scale_to(sig, blocks, amp, involved):
    """Scale planted signal so the RMS (over involved channels and bins) of its all-blocks
    beat-phase average equals amp (channel-SD units)."""
    P = blocks.average(sig).mean(0)
    P = P - P.mean(0, keepdims=True)
    r = np.sqrt(np.mean(P[:, involved] ** 2))
    return sig * (amp / r) if r > 0 else sig


def plant(kind, n_ch, blocks, amp, rng, frac=0.25, env=None):
    """Planted signal (N_SAMP, n_ch). kind: clock_ring | clock_line | acoustic.
    A random fraction `frac` of channels (>= 2) is involved; others get zero."""
    sig = np.zeros((N_SAMP, n_ch))
    k = max(2, int(round(frac * n_ch)))
    inv = rng.choice(n_ch, k, replace=False)
    u = blocks.u
    ok = u >= 0
    gain = np.abs(rng.normal(1, 0.3, k))
    if kind == "clock_ring":
        phi = rng.uniform(0, 2 * np.pi, k)
        sig[np.ix_(ok, inv)] = gain * np.cos(2 * np.pi * u[ok, None] + phi)
    elif kind == "clock_line":
        phi = rng.uniform(0, 2 * np.pi)
        sig[np.ix_(ok, inv)] = gain * rng.choice([-1, 1], k) * np.cos(2 * np.pi * u[ok, None] + phi)
    elif kind == "acoustic":
        e = np.maximum(onset_envelope() if env is None else env, 0)
        lag = rng.uniform(0.05, 0.25, k)                         # s
        tt = np.arange(0, 0.6, 1 / FS)
        for j, (c, L) in enumerate(zip(inv, lag)):
            kern = np.exp(-0.5 * ((tt - L) / 0.04) ** 2)
            sig[:, c] = gain[j] * np.convolve(e, kern)[:N_SAMP]
        sig -= sig.mean(0)
    else:
        raise ValueError(kind)
    return _scale_to(sig, blocks, amp, inv), inv


# --------------------------------------------------------------------------- rule
def run_rule(TA, TA_off, TA_four, alpha=0.05, signflips=2000):
    """Three-way outcome (Project 1 rule). TA (1, blocks, bins, C); nulls (draws, blocks, bins, C).
    TA_four may be a zero-argument callable; it is then only evaluated if the offset null passes in
    both directions (the outcome cannot be 'locked' or 'ring' otherwise), and p_dec_four is NaN."""
    n_b = TA.shape[1]
    w, half, grp = np.ones(n_b), np.arange(n_b) % 2, np.zeros(n_b, int)
    obs = evaluate(TA, w, half, grp, "pca", signflips)
    off = evaluate(TA_off, w, half, grp, "pca", 1)
    p_dec_off = p_value(obs["decoding"][0], off["decoding"])
    if callable(TA_four) and not np.all(p_dec_off <= alpha):
        p_dec_four = np.full(2, np.nan)
    else:
        four = evaluate(TA_four() if callable(TA_four) else TA_four, w, half, grp, "pca", 1)
        p_dec_four = p_value(obs["decoding"][0], four["decoding"])
    p_area = obs["area_signflip_p"][0]
    locked = bool(np.all(p_dec_off <= alpha) and np.all(np.nan_to_num(p_dec_four, nan=1.0) <= alpha))
    ring = locked and bool(np.all(p_area <= alpha))
    outcome = "ring" if ring else ("locked" if locked else "none")
    return outcome, dict(p_area=p_area.tolist(), p_dec_off=p_dec_off.tolist(), p_dec_four=p_dec_four.tolist(),
                         decoding=obs["decoding"][0].tolist(), area=obs["area"][0].tolist(),
                         axis_ratio=obs["axis_ratio"][0].tolist())
