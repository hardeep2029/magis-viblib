# MAGIS-viblib

[![License: BSD 3-Clause](https://img.shields.io/badge/License-BSD%203--Clause-blue.svg)](LICENSE)
![Python](https://img.shields.io/badge/Python-3.10%2B-blue)
![Development Status](https://img.shields.io/badge/Status-Pre--Alpha-orange)

**Scientific Python library for vibration, seismic, and spectral data analysis supporting the MAGIS experiment.**

MAGIS-viblib is developed to support experimental characterization and vibration-induced noise analysis for the Matter-wave Atomic Gradiometer Interferometric Sensor (MAGIS) experiment.

The library provides reusable numerical tools for processing experimental measurements, manipulating spectral quantities, characterizing mechanical systems, and investigating vibration-induced noise in precision measurement systems.

Its primary objective is to establish a consistent, reliable, and reproducible framework for experimental vibration analysis while reducing repetitive programming across research workflows.

Although developed in the context of MAGIS, the numerical methods are intended to be applicable to experimental physics, mechanical vibration analysis, seismic measurements, and other precision measurement experiments.

> **Development status:** Early-stage development (v0.1.0). Functionality and interfaces may evolve as experimental requirements develop.

## Design Philosophy

MAGIS-viblib is developed with the following priorities:

- Physical and mathematical correctness.
- Numerical accuracy and stability.
- Reproducibility of scientific results.
- Simplicity and clarity of implementation.
- Modularity and maintainability.
- Explicit documentation of physical units, assumptions, and numerical limitations.

Reusable numerical routines are kept independent of experiment-specific analysis, visualization, and file handling wherever practical.

The library primarily relies on NumPy and SciPy for numerical computations and Matplotlib for scientific visualization.

## Current Capabilities

### Experimental Data Handling

- Reading single-column numerical data files.
- Reading frequency and spectral amplitude data from CSV files.
- Supporting configurable delimiters, column selection, and header handling.

### Spectral Processing

- Alignment of spectra defined on different frequency grids.
- Linear interpolation within shared frequency support.
- Frequency-band selection without extrapolation.
- Comparison of amplitude and power spectral densities.

### Physical Quantity Conversion

- Conversion of acceleration ASD to velocity ASD.
- Explicit handling of undefined zero-frequency conversions.

### Multiaxis Vibration Analysis

- Root-sum-square combination of horizontal vibration components.
- Alignment of measurements with different frequency grids.

### Spectral Integration

- Calculation of band-limited RMS from amplitude spectral densities.
- Comparison of integrated spectral power and RMS.
- Cumulative integration of spectral power differences.

## Installation

### Requirements

- Python >= 3.10
- NumPy >= 1.24
- SciPy >= 1.10
- Matplotlib >= 3.7

Dependencies are defined in `pyproject.toml` and installed automatically during package installation.

### Install from GitHub

```bash
git clone https://github.com/hardeep2029/magis-viblib.git
cd magis-viblib

python -m pip install .
```

### Editable Installation

For active development, install the package in editable mode:

```bash
python -m pip install -e .
```

An editable installation allows changes to the local source code to be used without reinstalling the package after every modification. Running Python sessions or Jupyter kernels may need to be restarted.

### Verify Installation

```python
import magis_viblib

print(magis_viblib.__file__)
```

The distribution is installed as `magis-viblib` and imported in Python as `magis_viblib`.

## Quick Start

### Read an Experimental Spectrum

Assume the measurement file contains frequency in Hz and the corresponding ASD in two columns.

```python
from magis_viblib.io import read_asd_csv

f, asd = read_asd_csv("measurement.csv")
```

### Convert Acceleration ASD to Velocity ASD

```python
from magis_viblib.convert import accel_asd_to_velocity_asd

asd_velocity = accel_asd_to_velocity_asd(f, asd)
```

For positive frequencies, the conversion is

$$
A_v(f) = \frac{A_a(f)}{2\pi f}.
$$

The zero-frequency value is undefined and is returned as NaN.

### Calculate Band-Limited RMS

```python
from magis_viblib.integrate import rms_from_asd

rms = rms_from_asd(
    f,
    asd,
    fmin=1.0,
    fmax=100.0
)

print(rms)
```

For a one-sided ASD, the band-limited RMS of the corresponding fluctuation is

$$
x_{\mathrm{RMS}} =
\sqrt{
\int_{f_{\min}}^{f_{\max}}
A_x^2(f)\,df
}.
$$

The current implementation integrates the available finite samples within the requested frequency band using Simpson's rule. It does not interpolate additional samples at the requested band boundaries.

### Compare Two Experimental Measurements

```python
import matplotlib.pyplot as plt

from magis_viblib.io import read_asd_csv
from magis_viblib.compare import asd_difference

f1, asd1 = read_asd_csv("measurement_before.csv")
f2, asd2 = read_asd_csv("measurement_after.csv")

f, delta_asd = asd_difference(
    f1,
    asd1,
    f2,
    asd2
)

plt.plot(f, delta_asd)
plt.axhline(0, color="black", linestyle="--")
plt.xscale("log")

plt.xlabel("Frequency (Hz)")
plt.ylabel("ASD difference")
plt.grid(True, which="both", alpha=0.3)

plt.show()
```

The spectral difference is defined as

$$
\Delta A(f) =
A_{\mathrm{after}}(f) -
A_{\mathrm{before}}(f).
$$

Positive values indicate an increase in spectral amplitude, while negative values indicate a reduction.

### Compare Integrated Vibration Levels

```python
from magis_viblib.compare import band_comparison

results = band_comparison(
    f1,
    asd1,
    f2,
    asd2,
    fmin=1.0,
    fmax=100.0
)

print("RMS before:", results["root_integral1"])
print("RMS after:", results["root_integral2"])
print("Percentage change:", results["percent_root_change"])
```

The comparison is restricted to the available shared frequency support and uses trapezoidal integration.

## Scientific and Numerical Conventions

### Spectral Quantities

The library distinguishes between amplitude spectral density (ASD), power spectral density (PSD), Fourier amplitudes, and transfer-function magnitudes.

For consistent spectral conventions,

$$
S_x(f) = A_x^2(f),
$$

where $S_x(f)$ is the PSD and $A_x(f)$ is the ASD of the physical quantity $x$.

Typical units are:

| Physical quantity | ASD units |
| --- | --- |
| Displacement | m/√Hz |
| Velocity | (m/s)/√Hz |
| Acceleration | (m/s²)/√Hz |
| Angular displacement | rad/√Hz |
| Angular velocity | (rad/s)/√Hz |
| Angular acceleration | (rad/s²)/√Hz |

Frequency values are expressed in Hz. Spectral integration examples assume one-sided ASDs.

Users must ensure that the input spectra have consistent physical units and spectral normalization.

### Frequency Grid Alignment

Measurements may have different frequency sampling and resolution.

The spectral comparison routines construct a common grid using the union of the measured frequencies within their shared support. Both spectra are linearly interpolated onto this grid.

Duplicate frequency samples are averaged, and requested frequency-band boundaries within the common support are included.

Extrapolation is avoided.

Interpolation does not improve the original measurement resolution. Particular care is required when analyzing narrow resonances or sparsely sampled spectral features.

### Spectral Integration

The library currently provides both Simpson and trapezoidal integration methods through different analysis functions.

Integration results may depend on frequency resolution, sampling, interpolation, and the selected integration boundaries.

The numerical method and effective frequency interval should be considered when comparing integrated results.

### Combining Spectral Components

For two orthogonal vibration components, a combined spectral magnitude can be defined as

$$
A_{\mathrm{horizontal}}(f) =
\sqrt{
A_x^2(f)+A_y^2(f)
}.
$$

This describes the total spectral power of the two-dimensional vector motion.

When combining contributions to the same scalar observable, correlations must be considered. For two additive contributions,

$$
S_{\mathrm{total}}(f) =
S_1(f)+S_2(f)+
2\operatorname{Re}[S_{12}(f)],
$$

where $S_{12}(f)$ is the cross-spectral density.

Root-sum-square combination of scalar noise contributions is appropriate when the relevant cross-spectral contribution vanishes.

### Interpretation of Spectral Differences

The pointwise difference between two ASDs is not generally the ASD of the difference between the underlying time-domain signals.

Similarly, subtracting two PSDs describes a change in spectral power and does not necessarily identify an independent noise source.

Transfer-function magnitudes can be compared using the same numerical alignment and subtraction procedures, but their differences and integrals should not be interpreted as physical ASDs, PSDs, or vibration variances.

## Library Organization

```text
magis-viblib/
├── magis_viblib/
│   ├── __init__.py
│   ├── io.py
│   ├── convert.py
│   ├── combine.py
│   ├── integrate.py
│   └── compare.py
├── .gitignore
├── pyproject.toml
└── README.md
```

| Module | Responsibility |
| --- | --- |
| `io.py` | Reading experimental measurement files |
| `convert.py` | Conversion between physical spectral quantities |
| `combine.py` | Combination of multiple spectral components |
| `integrate.py` | Spectral integration and RMS calculations |
| `compare.py` | Spectral alignment and quantitative comparison |

## Development Roadmap

The scientific scope of MAGIS-viblib is expected to expand with experimental requirements.

Planned areas of development include:

- [ ] Extended displacement, velocity, and acceleration conversions.
- [ ] Angular motion and rotational vibration analysis.
- [ ] Generalized multiaxis spectral processing.
- [ ] Consistent spectral integration and cumulative RMS routines.
- [ ] PSD and ASD estimation from time-domain measurements.
- [ ] Cross-spectral density and coherence analysis.
- [ ] Transfer-function estimation.
- [ ] Mechanical resonance identification and characterization.
- [ ] Vibration isolation, damping, and transmissibility analysis.
- [ ] Seismic and structural vibration characterization.
- [ ] Experimental uncertainty propagation.
- [ ] Vibration noise budgeting.
- [ ] Atom interferometer vibration sensitivity functions.
- [ ] Vibration-induced phase noise analysis relevant to MAGIS.
- [ ] Standardized scientific visualization.
- [ ] Comprehensive numerical validation and unit testing.

New functionality should be introduced incrementally, with priority given to experimentally relevant applications and scientifically validated numerical methods.

## Experimental Analysis Workflow

It is recommended to maintain experiment-specific data and analysis separately from the reusable library.

```text
Projects/
├── magis-viblib/
└── Vibration_Analysis/
    └── experiment_1/
        ├── analysis.ipynb
        ├── measurement_before.csv
        └── measurement_after.csv
```

Install `magis-viblib` into the Python environment used by the analysis notebooks.

This separation allows numerical methods to be developed, maintained, and version-controlled independently of experimental datasets and individual analysis workflows.

## Development and Contribution

Install the package with its development dependencies:

```bash
python -m pip install -e ".[dev]"
```

Development should follow these principles:

- Establish the physical and mathematical formulation before implementation.
- Reuse existing library functionality wherever appropriate.
- Document physical units, assumptions, and numerical limitations.
- Validate input data and handle numerical singularities explicitly.
- Avoid silent extrapolation and unjustified physical approximations.
- Keep numerical computations independent of plotting and file handling.
- Validate new routines against analytical solutions or synthetic datasets.
- Preserve backward compatibility wherever practical.

### Testing

As the test suite develops, tests can be executed from the repository root using

```bash
python -m pytest
```

Numerical validation should include analytical reference solutions, synthetic spectra, nonuniform frequency grids, limiting cases, and invalid inputs.

Both physical correctness and numerical correctness should be considered.

## License

## License

MAGIS-viblib is distributed under the BSD 3-Clause License.

See the [LICENSE](LICENSE) file for the full licensing terms.