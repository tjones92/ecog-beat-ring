"""Extended (nonlinear-feature) TRF, 'trfx', and the nonlinear acoustic plants (2026-12-03).

Written after nonlinear_check.py showed rotating leftover of nonlinear acoustic responses in the
TRF600 residual (area p <= 0.05 in both halves in 10/60 runs, substrate 0/200), and BEFORE any
beat-phase average of unshuffled HFA. contrasts.py is left unchanged.

trfx = TRF600 (same ridge, cross-fitting and lambda selection) with 16 features instead of 9:
  base (9)          8 PCs of stim32 log-bands + rectified onset envelope (as TRF600)
  adapted onset (2) e / (1 + h_tau / mean h_tau), h_tau a causal exponential average of the past
                    rectified onset, tau = 0.25 s and 2.0 s
  compressed (1)    sqrt of the rectified onset
  band flux (4)     first 4 PCs of the per-band rectified log-spectral flux (32 bands)
The features are meant to SPAN the plausible nonlinear mechanisms, not to copy the planted ones:
the planted adaptation uses tau 0.6 s and gain 2, the planted compression is tanh, the planted
spectral tuning is the flux of 3 adjacent bands. Passing the planted check is still partly by
construction, and that caveat stands in every report.

plant_nl() is copied verbatim (logic) from nonlinear_check.py.
"""
import numpy as np
import scipy.io as sio

from contrasts import TRF, acoustic_features
from core import FS, N_SAMP, RAW, _scale_to, onset_envelope

_e = np.maximum(onset_envelope(), 0)
_L = np.log(sio.loadmat(RAW / "thewall1_stim32.mat", squeeze_me=True)["stim32"] + 1e-3)
_band_flux = np.r_[np.zeros((1, _L.shape[1])), np.maximum(np.diff(_L, axis=0), 0)]


def _adapt(e, tau, gain):
    a = np.exp(-1 / (tau * FS))
    h = np.zeros(N_SAMP)
    for i in range(1, N_SAMP):
        h[i] = a * h[i - 1] + (1 - a) * e[i - 1]
    return e / (1 + gain * h / h.mean())


def ext_features():
    bf = _band_flux - _band_flux.mean(0)
    U, s, _ = np.linalg.svd(bf / (bf.std(0) + 1e-12), full_matrices=False)
    extra = np.column_stack([_adapt(_e, 0.25, 1.0), _adapt(_e, 2.0, 1.0), np.sqrt(_e), U[:, :4] * s[:4]])
    extra = (extra - extra.mean(0)) / extra.std(0)
    return np.column_stack([acoustic_features(), extra])


def TRFX(blocks):
    return TRF(blocks, 0.6, feats=ext_features())


# --------------------------------------------------------------------------- nonlinear plants
DRIVES = {"adapt": _adapt(_e, 0.6, 2.0), "saturate": np.tanh(_e / np.median(_e[_e > 0]))}


def plant_nl(kind, n_ch, blocks, amp, rng, frac=0.25):
    k = max(2, int(round(frac * n_ch)))
    inv = rng.choice(n_ch, k, replace=False)
    gain = np.abs(rng.normal(1, 0.3, k))
    lag = rng.uniform(0.05, 0.25, k)
    tt = np.arange(0, 0.6, 1 / FS)
    sig = np.zeros((N_SAMP, n_ch))
    for j, c in enumerate(inv):
        if kind == "spectral":
            m = rng.integers(1, _L.shape[1] - 1)
            d = _band_flux[:, m - 1:m + 2].sum(1)
        else:
            d = DRIVES[kind]
        kern = np.exp(-0.5 * ((tt - lag[j]) / 0.04) ** 2)
        sig[:, c] = gain[j] * np.convolve(d, kern)[:N_SAMP]
    sig -= sig.mean(0)
    return _scale_to(sig, blocks, amp, inv)
