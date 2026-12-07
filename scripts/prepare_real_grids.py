#!/usr/bin/env python3
"""Extract the published energy axes, without reaction values, from pinned inputs."""

import argparse
import csv
import hashlib
from pathlib import Path
import struct
import urllib.request

import h5py
import numpy as np


ISOTOPES = ("H1", "C12", "O16", "Al27", "Si28", "Cr52", "Fe54", "Fe56", "Fe57",
            "Ni58", "Ni60", "Cu63", "Zr90", "Mo98", "W182", "W184", "W186", "Pb208")
LIBRARIES = {
    "fendl": ("FENDL-3.1d", "1282482da532273fa82b572335e9a69bfbd5c2e1", "300K"),
    "endf": ("ENDF-B-VIII.0-NNDC", "466ab3042f70e60b693fbbd3f6f15f30dba7cd1d", "294K"),
    "endf0": ("ENDF-B-VIII.0-NNDC", "466ab3042f70e60b693fbbd3f6f15f30dba7cd1d", "0K"),
}
FIELDS = ("library", "isotope", "temperature", "points", "repeated", "min_eV", "max_eV",
          "hdf5_sha256", "axes_sha256", "url")


def extract(library, cache, destination):
    name, revision, temperature = LIBRARIES[library]
    cache.mkdir(parents=True, exist_ok=True)
    destination.mkdir(parents=True, exist_ok=True)
    binary = destination / f"{library}.axes"
    temporary = binary.with_suffix(".tmp")
    rows = []
    with temporary.open("wb") as output:
        output.write(struct.pack("<8sI", b"XSGRID1", len(ISOTOPES)))
        for isotope in ISOTOPES:
            file = cache / f"{isotope}.h5"
            url = (f"https://raw.githubusercontent.com/openmc-data-storage/{name}/{revision}"
                   f"/h5_files/neutron/{isotope}.h5")
            if not file.exists():
                partial = file.with_suffix(".partial")
                urllib.request.urlretrieve(url, partial)
                partial.replace(file)
            with h5py.File(file) as source:
                axis = np.asarray(source[isotope]["energy"][temperature], dtype="<f8")
            differences = np.diff(axis)
            if len(axis) < 2 or not np.all(np.isfinite(axis)) or axis[0] <= 0 or np.any(differences < 0):
                raise ValueError(f"Invalid grid: {library}/{isotope}")
            data = axis.tobytes()
            output.write(struct.pack("<I", len(axis)))
            output.write(data)
            with file.open("rb") as source:
                source_hash = hashlib.file_digest(source, "sha256").hexdigest()
            rows.append((library, isotope, temperature, len(axis), int(np.sum(differences == 0)),
                         axis[0], axis[-1], source_hash, hashlib.sha256(data).hexdigest(), url))
    temporary.replace(binary)
    with (destination / f"{library}-manifest.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(FIELDS)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", choices=LIBRARIES)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=Path("build/real"))
    args = parser.parse_args()
    extract(args.library, args.cache, args.out)


if __name__ == "__main__":
    main()
