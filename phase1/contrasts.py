"""Clock-vs-sound contrast candidates (Phase 1 design §5). Chosen among on planted data only.

trf<L>  Encoding-model residual. Ridge TRF from acoustic features (stim32 log-bands reduced to 8 PCs,
        plus the rectified onset envelope; z-scored) at lags 0..L. Cross-fitted: samples in blocks of
        half h get residuals from the model trained on half 1-h, so every residual is out of sample.
        Ridge per channel from a grid, by inner 2-fold CV over the training half's blocks. The ring
        rule (with its Fourier null) is applied to the residual time series.
const   Constant-vs-scaled regression. Within each block, every phase bin's per-beat means y_b are
        regressed on [1, drive_b]; the loop is built from the constant term, i.e. the part of the
        beat-locked response that does not scale with that beat's acoustic drive. This is the
        continuous version of the planned accent split (which is dropped: blocks with no low-accent
        beat would leave empty averages). The constant term is a linear map of the time series, so it
        is built as a weight matrix with the same layout as Blocks.W and gets the same nulls.
        drive_b = mean rectified onset envelope over [t_b - 0.15 s, t_{b+1} - 0.15 s): the onsets that
        a 50-250 ms response would place inside cycle b (fixed before any planted run).
"""
import numpy as np
import scipy.io as sio
import scipy.sparse as sp

from core import FIRST_BEAT, FS, N_SAMP, RAW, onset_envelope

LAMBDAS = np.logspace(0, 5, 6)


def acoustic_features(n_pc=8):
    S = sio.loadmat(RAW / "thewall1_stim32.mat", squeeze_me=True)["stim32"]
    L = np.log(S + 1e-3)
    L = (L - L.mean(0)) / L.std(0)
    U, s, _ = np.linalg.svd(L, full_matrices=False)
    F = np.column_stack([U[:, :n_pc] * s[:n_pc], np.maximum(onset_envelope(), 0)])
    return (F - F.mean(0)) / F.std(0)


def lagged(F, lag_s):
    n = int(round(lag_s * FS)) + 1
    out = np.zeros((F.shape[0], F.shape[1] * n))
    for k in range(n):
        out[k:, k * F.shape[1]:(k + 1) * F.shape[1]] = F[:F.shape[0] - k]
    return out


class TRF:
    def __init__(self, blocks, lag_s, feats=None):
        self.B = blocks
        self.D = lagged(acoustic_features() if feats is None else feats, lag_s)
        self.D = np.column_stack([self.D, np.ones(N_SAMP)])
        bl = np.full(N_SAMP, -1)
        bl[blocks.sel] = blocks.block
        self.sample_block = bl
        self.svd = {}
        for h in (0, 1):
            tr = np.flatnonzero((bl >= 0) & (blocks.half[np.maximum(bl, 0)] == h))
            inner = (bl[tr] // 2) % 2                     # inner folds: alternate blocks within the half
            folds = []
            for f in (0, 1):
                a, v = tr[inner != f], tr[inner == f]
                folds.append((a, v, np.linalg.svd(self.D[a], full_matrices=False)))
            self.svd[h] = (tr, np.linalg.svd(self.D[tr], full_matrices=False), folds)

    @staticmethod
    def _coef(svd, Y, lam):
        U, s, Vt = svd
        return Vt.T @ ((s / (s ** 2 + lam))[:, None] * (U.T @ Y))

    def residual(self, Z):
        """Cross-fitted residual (N_SAMP, C); zero outside analysed blocks."""
        R = np.zeros_like(Z)
        for h in (0, 1):
            tr, svd, folds = self.svd[h]
            scale = svd[1][0] ** 2
            err = np.zeros((len(LAMBDAS), Z.shape[1]))
            for a, v, fsvd in folds:
                UtY = fsvd[0].T @ Z[a]
                for i, lam in enumerate(LAMBDAS * scale * 1e-4):
                    U, s, Vt = fsvd
                    beta = Vt.T @ ((s / (s ** 2 + lam))[:, None] * UtY)
                    err[i] += np.sum((Z[v] - self.D[v] @ beta) ** 2, 0)
            best = err.argmin(0)
            te = np.flatnonzero((self.sample_block >= 0) & (self.B.half[np.maximum(self.sample_block, 0)] != h))
            UtY = svd[0].T @ Z[tr]
            for i, lam in enumerate(LAMBDAS * scale * 1e-4):
                c = np.flatnonzero(best == i)
                if len(c):
                    U, s, Vt = svd
                    beta = Vt.T @ ((s / (s ** 2 + lam))[:, None] * UtY[:, c])
                    R[np.ix_(te, c)] = Z[np.ix_(te, c)] - self.D[te] @ beta
        return R


def beat_drive(blocks):
    e = np.maximum(onset_envelope(), 0)
    t = np.arange(N_SAMP) / FS
    tb = blocks.tb
    return np.array([e[(t >= tb[b] - 0.15) & (t < tb[b + 1] - 0.15)].mean() for b in range(len(tb) - 1)])


def const_W(blocks, drive=None):
    """Weight matrix (blocks*bins, len(sel)) giving each block's constant-term loop."""
    drive = beat_drive(blocks) if drive is None else drive
    u = blocks.u[blocks.sel]
    beat = np.floor(u).astype(int)
    count = np.zeros((len(blocks.tb), blocks.bins))
    np.add.at(count, (beat, blocks.bin), 1)
    wb = np.zeros(len(blocks.tb))
    for b in range(blocks.n_blocks):
        beats = FIRST_BEAT + b * blocks.block_beats + np.arange(blocks.block_beats)
        Dm = np.column_stack([np.ones(len(beats)), drive[beats]])
        wb[beats] = np.linalg.pinv(Dm)[0]            # constant-term weights: sum 1, orthogonal to drive
    w = wb[beat] / count[beat, blocks.bin]
    rows = blocks.block * blocks.bins + blocks.bin
    return sp.csr_matrix((w, (rows, np.arange(len(blocks.sel)))), shape=blocks.W.shape)
