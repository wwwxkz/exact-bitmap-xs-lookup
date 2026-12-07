# Exact Bitmap Indexing with Anchored Ranks for Macroscopic Cross-Section Lookup

Reference C implementation, correctness verifiers, and benchmark/analysis scripts accompanying the manuscript:

> **Exact bitmap indexing with anchored ranks for macroscopic cross-section lookup**  
> Marcelo Rodrigues Campos (ORCID: [0000-0002-9351-8639](https://orcid.org/0000-0002-9351-8639))  
> Universidade Aberta, Lisboa, Portugal

## Overview

This repository contains the source code for:

* **8-byte tagged occupancy bitmap directory** (`src/energy_index.{h,c}`): stores 32 subcell occupancy bits, a 16-bit start rank, and a single-duplicate tag per coarse hash bin, with exact full-precision fallback.
* **Monotone piecewise-linear coordinate mapping** (`src/coordinate_map.{h,c}`): shared coordinate fit across nuclides to spread dense energy regions across coarse bins.
* **4-byte mixed-width anchored bitmap directory** (`src/anchored_index.{h,c}`): keeps absolute 16-bit ranks on short grids (`<= 65,535` knots) and uses sparse 32-bit tile anchors for long grids (`> 65,535` knots), bounding fallback search on offset overflow.
* **Verification and benchmark harnesses** (`src/verify.c`, `src/verify_extension.c`, `src/bench.c`, `src/real_bench.c`) built against unmodified vendored XSBench v20 CPU sources (`vendor/xsbench/`).
* **Experiment and analysis scripts** (`scripts/`): paired-block benchmark runners, evaluated nuclear energy-axis extraction (`FENDL-3.1d` and `ENDF/B-VIII.0`), and bootstrap statistical analysis.

## Repository Layout

```text
.
├── Makefile
├── LICENSE
├── src/                # Bitmap directories, coordinate map, verifiers, and benchmark harnesses
├── scripts/            # Paired timing runners, dataset preparation, and statistical analysis
└── vendor/xsbench/     # Unmodified XSBench v20 CPU sources (MIT License)
```

## Requirements

* Linux x86-64 with GCC (tested with GCC 14.2.0 and GCC 15.2.0), GNU Make, and OpenMP
* Python 3.12+ with `numpy` and `matplotlib` (for analysis/figures) and `h5py` (optional, for extracting evaluated nuclear energy grids from public HDF5 datasets)

## Build and Verify

```bash
# Build benchmark and reference binaries
make all

# Run exactness and edge-case verification suites
make test
make test-extension
make test-overflow
```

To check bit-for-bit agreement with the unmodified XSBench event driver:

```bash
python3 scripts/verify_official.py --output build/official_validation.txt
```

## Running Benchmarks

All benchmark scripts run single-threaded processes pinned to a single logical CPU (`--cpu`, default first available logical CPU) in randomized paired blocks.

```bash
# 1. Core XSBench uniform / sweep / skew / context suites
mkdir -p build/repeat
for suite in main sweep skew context; do
  python3 scripts/run_benchmarks.py "$suite" --output "build/repeat/$suite.csv"
done

# 2. Adaptive coordinate & compact 4-byte extension
mkdir -p build/extension-repeat
python3 scripts/run_extension.py native --output build/extension-repeat

# 3. Evaluated energy grids (requires downloading public HDF5 axes first)
python3 scripts/prepare_real_grids.py fendl --cache build/data/fendl
python3 scripts/prepare_real_grids.py endf --cache build/data/endf
python3 scripts/prepare_real_grids.py endf0 --cache build/data/endf
mkdir -p build/real-repeat
python3 scripts/run_real.py --out build/real-repeat
```

## License and Attribution

* Original code in `src/` and `scripts/`: MIT License (see [LICENSE](LICENSE)).
* Vendored sources in `vendor/xsbench/`: unmodified XSBench v20 OpenMP CPU sources (`ba08e5221af6106252b866e50ea123c69d31a4e2`), MIT License (see [vendor/xsbench/LICENSE](vendor/xsbench/LICENSE) and [vendor/xsbench/UPSTREAM.md](vendor/xsbench/UPSTREAM.md)).
