"""
viblib/combine.py

Functions that take two or more ASDs and combine them into one ASD-like
result. Pure functions only (no file I/O, no plotting) so they're easy to
test and reuse from any script.
"""
from __future__ import annotations
import numpy as np
from scipy.interpolate import interp1d


def combine_horizontal_asd(f_x: np.ndarray, asd_x: np.ndarray,
                            f_y: np.ndarray, asd_y: np.ndarray):
    """
    Combine two orthogonal horizontal ASDs (X and Y) into a single
    "side-to-side" horizontal ASD via root-sum-square (RSS):

        ASD_h(f) = sqrt(ASD_x(f)^2 + ASD_y(f)^2)

    Valid under the assumption that X and Y are statistically uncorrelated
    (true for two orthogonal axes of ground/floor motion).

    If f_x and f_y already match exactly, no interpolation is done. If they
    differ, Y is interpolated onto X's grid, restricted to the overlapping
    frequency range (no extrapolation, to avoid fabricating values outside
    what either channel actually measured).

    Returns
    -------
    f_common : np.ndarray
    asd_h    : np.ndarray
    """
    f_x = np.asarray(f_x, float)
    f_y = np.asarray(f_y, float)
    asd_x = np.asarray(asd_x, float)
    asd_y = np.asarray(asd_y, float)

    same_grid = (len(f_x) == len(f_y)) and np.allclose(f_x, f_y)

    if same_grid:
        f_common = f_x
        ax, ay = asd_x, asd_y
    else:
        fmin = max(f_x.min(), f_y.min())
        fmax = min(f_x.max(), f_y.max())
        m = (f_x >= fmin) & (f_x <= fmax)
        f_common = f_x[m]
        ax = asd_x[m]
        itp_y = interp1d(f_y, asd_y, bounds_error=False, fill_value=np.nan)
        ay = itp_y(f_common)

    asd_h = np.sqrt(ax**2 + ay**2)
    return f_common, asd_h


if __name__ == "__main__":
    # tiny self-test
    f = np.linspace(1, 10, 5)
    x = np.full_like(f, 3.0)
    y = np.full_like(f, 4.0)
    f_h, h = combine_horizontal_asd(f, x, f, y)
    assert np.allclose(h, 5.0)  # 3-4-5 triangle
    print("OK:", f_h, h)