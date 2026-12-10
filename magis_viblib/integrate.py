"""
magis_viblib/integrate.py

Functions that collapse an ASD down to a scalar (e.g. RMS over a band).
Pure functions only - no file I/O, no plotting.
"""
from __future__ import annotations
import numpy as np
from scipy.integrate import simpson


def rms_from_asd(f: np.ndarray, asd: np.ndarray,
                  fmin: float | None = None, fmax: float | None = None) -> float:
    """
    Compute the RMS of a quantity from its ASD, via Simpson's rule:

        RMS = sqrt( integral of ASD(f)^2 df, over [fmin, fmax] )

    NaNs in `asd` (e.g. from accel_asd_to_velocity_asd's DC point) are
    dropped before integrating rather than propagating to a NaN result.

    Parameters
    ----------
    f    : frequency array (Hz)
    asd  : ASD array, same length as f (any units)
    fmin, fmax : optional band restriction (Hz). None = no bound on that side.

    Returns
    -------
    rms : float, same units as `asd` (not ASD units - i.e. not per-sqrt(Hz))
    """
    f = np.asarray(f, float)
    asd = np.asarray(asd, float)

    m = np.isfinite(f) & np.isfinite(asd)
    if fmin is not None:
        m &= f >= fmin
    if fmax is not None:
        m &= f <= fmax

    f_band, asd_band = f[m], asd[m]
    if len(f_band) < 2:
        raise ValueError("Need at least 2 finite points in the requested band "
                          "to integrate.")

    variance = simpson(asd_band ** 2, x=f_band)
    return float(np.sqrt(max(variance, 0.0)))


if __name__ == "__main__":
    # tiny self-test: constant ASD = C over [f1, f2] => RMS = C * sqrt(f2 - f1)
    f = np.linspace(1.0, 11.0, 2001)  # fine grid for a good Simpson approximation
    C = 3.0
    asd = np.full_like(f, C)
    rms = rms_from_asd(f, asd)
    expected = C * np.sqrt(f[-1] - f[0])
    assert np.isclose(rms, expected, rtol=1e-4)
    print(f"OK: rms={rms:.6f}, expected={expected:.6f}")

    # band restriction + NaN handling
    asd_with_nan = asd.copy()
    asd_with_nan[0] = np.nan
    rms_band = rms_from_asd(f, asd_with_nan, fmin=5.0, fmax=9.0)
    expected_band = C * np.sqrt(9.0 - 5.0)
    assert np.isclose(rms_band, expected_band, rtol=1e-4)
    print(f"OK (band + NaN): rms={rms_band:.6f}, expected={expected_band:.6f}")