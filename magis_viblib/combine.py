"""
magis_viblib/combine.py

Functions that take two or more ASDs and combine them into one ASD-like
result. Pure functions only (no file I/O, no plotting) so they're easy to
test and reuse from any script.
"""
from __future__ import annotations
import numpy as np
from scipy.interpolate import interp1d
from os import PathLike

from .io import read_asd_csv
from .spectral import align_spectra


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


def read_combined_asd_csv(files, fmin=None, fmax=None, *, frequency_col=0, asd_col=1, asd_cols=None, delimiter=",", skiprows=0):
    """
    Read and combine ASD measurements in quadrature.

    Parameters
    ----------
    files : str, PathLike, or sequence of paths
        A single CSV file or multiple CSV files representing
        orthogonal components of a measured quantity.

        All ASDs must have the same physical units.

    fmin : float, optional
        Lower frequency bound in Hz.

    fmax : float, optional
        Upper frequency bound in Hz.

    Returns
    -------
    f : ndarray
        Common frequency grid in Hz.

    asd : ndarray
        Combined amplitude spectral density, in the same
        units as the input ASDs.

    Notes
    -----
    Multiple ASDs are combined according to:

        ASD_total = sqrt(ASD_1**2 + ASD_2**2 + ...)

    Interpolation is performed only within the common
    frequency range. No extrapolation is performed.
    """

    # Convert a single file path into a list.
    if isinstance(files, (str, PathLike)):
        files = [files]
    else:
        files = list(files)

    if not files:
        raise ValueError("At least one CSV file must be provided.")

    spectra = []

    if asd_cols is None:
        asd_cols = (asd_col,)
    else:
        asd_cols = tuple(asd_cols)

    if not asd_cols:
        raise ValueError("At least one ASD column index must be specified.")

    if len(set(asd_cols)) != len(asd_cols):
        raise ValueError("ASD columns should be unique. Duplicate indices found.")

    if frequency_col in asd_cols:
        raise ValueError("Frequency column index cannot be the same as any ASD column index.")

    for file in files:
        for col in asd_cols:
            f, asd = read_asd_csv(file, delimiter=delimiter, skiprows=skiprows, frequency_col=frequency_col, asd_col=col)
            
            f = np.asarray(f, dtype=float)
            asd = np.asarray(asd, dtype=float)

            if not np.all(np.isfinite(asd)) or np.any(asd < 0):
                raise ValueError(f"Invalid ASD values in {file}, column {col}")

            # Reuse existing spectral cleaning and alignment.
            f, asd, _ = align_spectra(f, asd, f, asd)

            spectra.append((f, asd))

    # Determine the common frequency range.
    lo = max(f[0] for f, _ in spectra)
    hi = min(f[-1] for f, _ in spectra)

    if fmin is not None:
        lo = max(lo, fmin)

    if fmax is not None:
        hi = min(hi, fmax)

    if hi <= lo:
        raise ValueError("No nonzero common frequency interval.")

    # Construct a common frequency grid.
    grid = np.unique(np.concatenate(
        [
            np.array([lo, hi]),
            *[f[(f > lo) & (f < hi)] for f, _ in spectra]
        ]
    ))

    # Interpolate each component onto the common grid.
    components = np.array([
        np.interp(grid, f, asd)
        for f, asd in spectra
    ])

    # Quadrature combination.
    asd_total = np.hypot.reduce(components, axis=0)

    return grid, asd_total

if __name__ == "__main__":
    # tiny self-test
    f = np.linspace(1, 10, 5)
    x = np.full_like(f, 3.0)
    y = np.full_like(f, 4.0)
    f_h, h = combine_horizontal_asd(f, x, f, y)
    assert np.allclose(h, 5.0)  # 3-4-5 triangle
    print("OK:", f_h, h)