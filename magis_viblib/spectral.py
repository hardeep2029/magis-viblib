""" General purpose spectral analysis functions."""

import numpy as np

def _clean(f, amplitude):
    f = np.asarray(f, dtype=float).ravel()
    amplitude = np.asarray(amplitude, dtype=float).ravel()
    if f.size != amplitude.size:
        raise ValueError("Frequency and amplitude arrays must have equal length")
    ok = np.isfinite(f) & np.isfinite(amplitude)
    f, amplitude = f[ok], amplitude[ok]
    if np.any(amplitude < 0):
        raise ValueError("Amplitude spectra must be nonnegative")
    if f.size < 2:
        raise ValueError("At least two finite points required")
    order = np.argsort(f, kind="stable")
    f, amplitude = f[order], amplitude[order]
    # Repeated sample frequencies are averaged, avoiding undefined interp behavior.
    unique, start, counts = np.unique(f, return_index=True, return_counts=True)
    summed = np.add.reduceat(amplitude, start)
    amplitude = summed / counts
    if unique.size < 2:
        raise ValueError("At least two distinct frequencies required")
    return unique, amplitude


def align_spectra(f1, a1, f2, a2, fmin=None, fmax=None):
    """Return f, a1(f), a2(f) on the union grid within shared support.

    Includes the exact overlap endpoints (or specified band endpoints).
    Uses *linear amplitude interpolation* and never extrapolates.
    """
    f1, a1 = _clean(f1, a1)
    f2, a2 = _clean(f2, a2)
    lo, hi = max(f1[0], f2[0]), min(f1[-1], f2[-1])
    if fmin is not None:
        lo = max(lo, float(fmin))
    if fmax is not None:
        hi = min(hi, float(fmax))
    if hi <= lo:
        raise ValueError("No nonzero common frequency interval")
    grid = np.unique(np.r_[lo, hi, f1[(f1 > lo) & (f1 < hi)],
                           f2[(f2 > lo) & (f2 < hi)]])
    return grid, np.interp(grid, f1, a1), np.interp(grid, f2, a2)