"""Compare two real, nonnegative amplitude spectra on different frequency grids.

No file I/O or plotting. Inputs can represent ASDs or transfer-function
magnitudes, but the physical interpretation of integrals depends on units.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid

from .combine import read_combined_asd_csv

from .spectral import align_spectra


def asd_difference(f1, a1, f2, a2, **bounds):
    """Pointwise change in amplitude spectrum (second minus first)."""
    f, x, y = align_spectra(f1, a1, f2, a2, **bounds)
    return f, y - x

def asd_difference_csv(files1, files2, fmin=None, fmax=None, **bounds):
    """
    Compare two ASD measurements loaded from CSV files.
    
    Each measurement can consist of a single CSV file or
    multiple CSV files representing orthogonal components.

    Multiple components are combined in quadrature before
    computing the signed spectral difference.

    Parameters
    ----------
    files1: str, PathLike, or sequence of paths
        Reference measurement.

    files2: str, PathLike, or sequence of paths
        Second measurement.

    Returns
    -------
    f: np.ndarray
        Frequency array (Hz) of the aligned spectra.
    
    delta_asd: np.ndarray
        ASD2- ASD1, same units as the input ASDs (e.g., m/s^2/sqrt(Hz)).
    """

    f1, asd1 = read_combined_asd_csv(files1, **bounds)
    f2, asd2 = read_combined_asd_csv(files2, **bounds)
  
    return asd_difference(f1, asd1, f2, asd2, fmin=fmin, fmax=fmax)


def psd_difference(f1, asd1, f2, asd2, **bounds):
    """Pointwise PSD difference from two ASDs (second minus first).

    Units are (signal unit)^2/Hz when inputs are signal unit/sqrt(Hz).
    For transfer-function magnitudes, this instead gives a squared-magnitude
    difference, NOT a physical PSD.
    """
    f, x, y = align_spectra(f1, asd1, f2, asd2, **bounds)
    return f, y**2 - x**2

def psd_difference_csv(
    files1,
    files2,
    fmin=None,
    fmax=None,
    **read_kwargs
):
    """Compute PSD2 - PSD1 from ASD CSV datasets."""

    f1, asd1 = read_combined_asd_csv(
        files1, **read_kwargs
    )

    f2, asd2 = read_combined_asd_csv(
        files2, **read_kwargs
    )

    return psd_difference(
        f1, asd1,
        f2, asd2,
        fmin=fmin,
        fmax=fmax
    )



def asd_ratio(f1, asd1, f2, asd2, **bounds):
    """
    Compute the ratio between two amplitude spectral densities.

    Both spectra are aligned onto a common frequency grid
    using linear interpolation without extrapolation.

    Parameters
    ----------
    f1, f2 : array_like
        Frequency arrays in Hz.

    asd1 : array_like
        Reference amplitude spectral density.

    asd2 : array_like
        Second amplitude spectral density, with the same
        physical units as asd1.

    fmin, fmax : float, optional
        Frequency bounds in Hz.

    Returns
    -------
    f : ndarray
        Common frequency grid in Hz.

    ratio : ndarray
        Dimensionless spectral ratio ASD2 / ASD1.
        Returns NaN wherever ASD1 is zero.
    """

    f, a1, a2 = align_spectra(
        f1, asd1, f2, asd2, **bounds
    )

    if np.any(a1 < 0) or np.any(a2 < 0):
        raise ValueError("ASD values must be non-negative.")

    ratio = np.divide(
        a2,
        a1,
        out=np.full_like(a1, np.nan, dtype=float),
        where=(a1 > 0)
    )

    return f, ratio

def asd_ratio_csv(files1, files2, fmin=None, fmax=None, **bounds):
    """
    Compute the ratio between two ASD measurements loaded
    from CSV files.

    Each measurement may consist of a single CSV file or
    multiple CSV files representing orthogonal components.

    Multiple components are combined in quadrature before
    computing the ratio.

    Parameters
    ----------
    files1 : str, PathLike, or sequence of paths
        Reference measurement.

    files2 : str, PathLike, or sequence of paths
        Second measurement.

    fmin, fmax : float, optional
        Frequency bounds in Hz.

    Returns
    -------
    f : ndarray
        Common frequency grid in Hz.

    ratio : ndarray
        Dimensionless spectral ratio ASD2 / ASD1.
    """

    f1, asd1 = read_combined_asd_csv(files1, **bounds)
    f2, asd2 = read_combined_asd_csv(files2, **bounds)

    return asd_ratio(f1, asd1, f2, asd2, fmin=fmin, fmax=fmax)

def cumulative_variance_difference(f1, asd1, f2, asd2, **bounds):
    """Cumulative integral of PSD2 - PSD1, using trapezoid integration.

    Only represents a difference in variance if inputs are genuine ASDs.
    """
    f, delta = psd_difference(f1, asd1, f2, asd2, **bounds)
    return f, cumulative_trapezoid(delta, f, initial=0.0)


def band_comparison(f1, a1, f2, a2, fmin=None, fmax=None):
    """Integrated squared amplitude and its changes in a shared band.

    When spectra are ASDs, `integral1`/`integral2` are variances and
    `root_integral1`/`root_integral2` are RMS values.
    With TF magnitudes, these are mathematical integrals only.
    """
    f, x, y = align_spectra(f1, a1, f2, a2, fmin=fmin, fmax=fmax)
    p1 = float(trapezoid(x*x, f))
    p2 = float(trapezoid(y*y, f))
    return {
        "fmin": float(f[0]), "fmax": float(f[-1]),
        "integral1": p1, "integral2": p2,
        "integral_difference": p2 - p1,
        "root_integral1": np.sqrt(p1), "root_integral2": np.sqrt(p2),
        "root_integral_difference": np.sqrt(p2)-np.sqrt(p1),
        "percent_root_change": 100*(np.sqrt(p2/p1)-1) if p1 > 0 else np.nan,
    }
