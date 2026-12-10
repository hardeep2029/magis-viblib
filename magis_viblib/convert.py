"""
magis_viblib/convert.py

Functions that take ONE ASD and reinterpret its units/scale (unlike
combine.py, which takes two-or-more ASDs and merges them). Pure functions
only - no file I/O, no plotting.
"""
from __future__ import annotations
import numpy as np


def accel_asd_to_velocity_asd(f: np.ndarray, asd_accel: np.ndarray) -> np.ndarray:
    """
    Convert an acceleration ASD to a velocity ASD:

        v(f) = a(f) / (2*pi*f)

    (Integrating acceleration once, in the frequency domain.)

    The DC point (f = 0) is physically undefined for this conversion
    (division by zero) and is returned as NaN rather than silently dropped,
    so the output stays the same length as f - consistent with the rest of
    the library's single-column convention.

    Parameters
    ----------
    f         : frequency array (Hz)
    asd_accel : acceleration ASD, same length as f, units (m/s^2)/sqrt(Hz)

    Returns
    -------
    asd_vel : np.ndarray, same length as f, units (m/s)/sqrt(Hz)
    """
    f = np.asarray(f, float)
    a = np.asarray(asd_accel, float)

    asd_vel = np.full_like(a, np.nan)
    nonzero = f != 0
    asd_vel[nonzero] = a[nonzero] / (2 * np.pi * f[nonzero])

    n_dc = np.sum(~nonzero)
    if n_dc:
        print(f"[accel_asd_to_velocity_asd] {n_dc} point(s) at f=0 are undefined "
              f"for this conversion and are set to NaN.")

    return asd_vel


if __name__ == "__main__":
    # tiny self-test: a(f) = 2*pi*f  =>  v(f) should be exactly 1 everywhere
    f = np.array([1.0, 2.0, 5.0, 10.0])
    a = 2 * np.pi * f
    v = accel_asd_to_velocity_asd(f, a)
    assert np.allclose(v, 1.0)
    print("OK:", v)

    # DC point handling
    f2 = np.array([0.0, 1.0, 2.0])
    a2 = np.array([5.0, 2 * np.pi, 4 * np.pi])
    v2 = accel_asd_to_velocity_asd(f2, a2)
    assert np.isnan(v2[0]) and np.allclose(v2[1:], [1.0, 1.0])
    print("OK (DC handling):", v2)