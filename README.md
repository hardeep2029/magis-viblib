# MAGIS-viblib

MAGIS-viblib is a scientific Python library for vibration, seismic, and spectral data analysis developed to support the Matter-wave Atomic Gradiometer Interferometric Sensor (MAGIS) experiment.

The library provides reusable numerical tools for processing experimental measurements, manipulating spectral quantities, characterizing mechanical systems, and evaluating vibration-induced noise.

Its primary objective is to establish a consistent, reliable, and reproducible framework for experimental vibration analysis while reducing repetitive analysis code across research workflows.

## Design Philosophy

MAGIS-viblib emphasizes physical correctness, numerical accuracy, simplicity, and reproducibility. Its functionality is organized into modular analysis routines that can be readily integrated into Python scripts and Jupyter notebooks.

Although developed in the context of MAGIS, the numerical tools are intended to be sufficiently general for applications in experimental physics, mechanical vibration analysis, seismic measurements, and precision measurement systems.

The library is intended to stay separate from experiment-specific notebooks, plots, and raw data.

## Features

- Read spectral measurements from CSV files.
- Convert and combine vibration spectra.
- Integrate an ASD to obtain a band-limited RMS value.
- Compare two amplitude spectra by subtracting them after aligning their frequency grids.

> **Note:** The ASD comparison interface below is the proposed `compare.py` / `read_asd_csv()` interface discussed for the library. Add those functions before using the examples if they are not yet in your checkout.

## Requirements

- Python 3.10 or newer (recommended)
- NumPy
- SciPy
- Matplotlib

Matplotlib is used in the plotting example but need not be a dependency of the library itself. Jupyter and pandas are optional analysis tools.

## Installation

Clone the repository:

```bash
git clone https://github.com/hardeep2029/magis-viblib.git
cd magis-viblib
```

If the repository has a `pyproject.toml` defining the package, install it in editable mode:

```bash
python -m pip install -e .
```

For a minimal setup without packaging metadata, install the numerical dependencies:

```bash
python -m pip install numpy scipy
```

For the plotting example:

```bash
python -m pip install matplotlib
```

Editable installation (`-e`) is useful during development: edits to the local package's source are used by Python without reinstalling the package (though you may need to reload modules or restart a notebook kernel).

## Quick start: compare two spectra

Assume each CSV has two columns, **frequency in Hz** and **spectral amplitude**, with no header:

```text
0.02,1.4e-9
0.03,1.2e-9
0.05,1.1e-9
...
```

From an analysis notebook or script, using the proposed API:

```python
import matplotlib.pyplot as plt
from magis_viblib.io import read_asd_csv
from magis_viblib.compare import asd_difference

f1, asd1 = read_asd_csv("measurement_before.csv")
f2, asd2 = read_asd_csv("measurement_after.csv")

f, delta_asd = asd_difference(f1, asd1, f2, asd2)

plt.plot(f, delta_asd)
plt.axhline(0, color="black", linestyle="--")
plt.xscale("log")
plt.xlabel("Frequency (Hz)")
plt.ylabel("ASD difference")
plt.grid(True, which="both", alpha=0.3)
plt.show()
```

The comparison returns

\[
\Delta A(f) = A_{\mathrm{after}}(f) - A_{\mathrm{before}}(f).
\]

- **Positive** values: the second spectrum has a larger amplitude at that frequency.
- **Negative** values: the second spectrum has a smaller amplitude.
- **Zero**: the amplitudes match.

The difference retains the same units as the input amplitude (for example, rad/√Hz for angular ASDs).

### Different frequency grids

Measurements may use different frequency bins. The proposed `asd_difference()` function sorts frequency values, removes duplicates, limits the comparison to the overlapping frequency range, and linearly interpolates the second spectrum onto the first spectrum's grid before subtraction. Narrow, undersampled resonances can be sensitive to interpolation; check the original spectra when interpreting sharp features.

### ASD versus transfer function

The same subtraction can be applied to the **magnitude** of a transfer function, but the result is then a *transfer-function magnitude difference*, not an ASD or a physical vibration PSD. Verify the meaning and units of the CSV columns before interpreting a result.

Also, the pointwise difference of two ASDs is **not**, in general, the ASD of the difference between the underlying time-domain signals; determining that would require their cross-spectral information.

## Keep analyses separate from the library

A useful local layout is:

```text
Projects/
├── magis-viblib/                 # Reusable library / Git repository
└── Vibration_Analysis/     # Private experimental work
    └── experiment_1/
        ├── analysis.ipynb
        ├── measurement_before.csv
        └── measurement_after.csv
```

Install `viblib` into the same Python environment used by your analysis notebooks. Notebooks, raw measurements, and figures can then remain outside the public library repository.

Changes to your local source files are **not automatically uploaded to GitHub**. Only files you intentionally commit and push are published; use `git status` to review changes before committing.

## Library organization

The intended modules and their roles are:

| Module | Responsibility |
| --- | --- |
| `io.py` | Read measurement files |
| `convert.py` | Convert spectral quantities |
| `combine.py` | Combine measured components |
| `integrate.py` | Integrate ASDs |
| `compare.py` | Compare two spectra |

Keep plotting and experiment-specific analysis in separate scripts or notebooks.

## Development

If tests are present, install pytest and run them from the repository root:

```bash
python -m pip install pytest
python -m pytest -q
```

## License

See the repository's license file, if present, for usage and redistribution terms.
