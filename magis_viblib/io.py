"""
magis_viblib/io.py

Functions for loading raw data off disk (CSV readers, etc). Keep this
module's functions dumb and literal - they just get bytes/text into numpy
arrays. Anything that transforms values (units, combining) belongs in
convert.py / combine.py instead.
"""
from __future__ import annotations
import numpy as np



def read_single_column_csv(path: str) -> np.ndarray:
    """
    Read a single-column CSV/text file into a 1D numpy array.

    Robust to:
      - a UTF-8 BOM at the start of the file
      - comma- or tab-delimited rows (only the first field is used)
      - blank lines (skipped)
      - comment lines starting with '#' (skipped)
      - a single non-numeric header line, e.g. "frequency" (skipped, with
        a printed warning so you notice if that wasn't intended)
    """
    vals = []
    with open(path, "r", encoding="utf-8-sig") as f:
        for i, raw in enumerate(f.read().splitlines()):
            s = raw.replace("\ufeff", "").strip()
            if not s or s.startswith("#"):
                continue
            if "," in s and "\t" not in s:
                v = s.split(",")[0]
            elif "\t" in s:
                v = s.split("\t")[0]
            else:
                v = s
            try:
                vals.append(float(v))
            except ValueError:
                if i == 0 or (i == 1 and len(vals) == 0):
                    print(f"[read_single_column_csv] Skipping non-numeric line "
                          f"in {path}: {raw!r}")
                    continue
                raise ValueError(
                    f"Could not parse line {i} of {path} as a number: {raw!r}"
                )
    return np.asarray(vals, float)

# To read the ASD files generated through the analysis
def read_asd_csv(
    path: str,
    delimiter: str = ",",
    skiprows: int = 0,
    frequency_col: int = 0,
    asd_col: int = 1
) -> tuple[np.ndarray, np.ndarray]:
    """
    Read frequency and ASD values from a CSV file.

    Returns
    -------
    f : np.ndarray
        Frequency array.
    asd : np.ndarray
        Amplitude spectral density array.
    """
    data = np.loadtxt(
        path,
        delimiter=delimiter,
        skiprows=skiprows,
        usecols=(frequency_col, asd_col),
        encoding="utf-8-sig",
        ndmin=2
    )

    return data[:, 0], data[:, 1]


if __name__ == "__main__":
    # tiny self-test
    import tempfile, os
    with tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False) as f:
        f.write("\ufeff1.0\n2.5\n\n3.75\n")
        path = f.name
    try:
        arr = read_single_column_csv(path)
        assert np.allclose(arr, [1.0, 2.5, 3.75])
        print("OK (basic):", arr)
    finally:
        os.remove(path)

    with tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False) as f:
        f.write("# frequency\n1.0\n2.5\n3.75\n")
        path = f.name
    try:
        arr = read_single_column_csv(path)
        assert np.allclose(arr, [1.0, 2.5, 3.75])
        print("OK (comment header):", arr)
    finally:
        os.remove(path)

    with tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False) as f:
        f.write("frequency\n1.0\n2.5\n3.75\n")
        path = f.name
    try:
        arr = read_single_column_csv(path)
        assert np.allclose(arr, [1.0, 2.5, 3.75])
        print("OK (bare text header):", arr)
    finally:
        os.remove(path)