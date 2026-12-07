#!/usr/bin/env python3
"""Run paired comparisons on the evaluated energy-axis panels."""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import random
import resource
import subprocess


LIBRARIES = ("fendl", "endf")
PROFILES = ("log-uniform", "bands", "midrange")
LAYOUTS = ("bounds32", "anchored16", "anchored_bitmap", "bitmap64", "mixed16", "mixed_bitmap")
FULL = tuple((layout, mapping, 100) for layout in LAYOUTS
             for mapping in ("log", "cdf"))
HALF = tuple((layout, mapping, 50) for layout in ("bounds32", "mixed16", "mixed_bitmap")
             for mapping in ("log", "cdf"))
TRIALS = FULL + HALF
FIELDS = ("library", "profile", "block", "order", "layout", "mapping", "budget_percent",
          "events", "warmup", "offset", "cpu", "binary_sha256", "axes_sha256", "bins",
          "index_bytes", "map_bytes", "wall_seconds", "cpu_seconds", "setup_cpu_seconds",
          "checksum", "warmup_checksum", "collision_bins", "escape_bins")
PROTOCOL = (11, 160_000, 35_000, 900_000_000)


def digest(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run_group(binary, axes, output, lib, profile, cpu, pilot):
    blocks, events, warmup, start = (2, 120_000, 25_000, 700_000_000) if pilot else PROTOCOL
    group = 3 * LIBRARIES.index(lib) + PROFILES.index(profile)
    order = random.Random(183762 + group)
    binary_hash, axes_hash = digest(binary), digest(axes)
    temp = output.with_suffix(".partial")
    with temp.open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(FIELDS)
        with subprocess.Popen([str(binary), "batch", str(axes), profile],
                              stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as process:
            for block in range(1, blocks + 1):
                offset = start + 10_000_000 * group + (block - 1) * events
                methods = list(TRIALS)
                order.shuffle(methods)
                checksums = set()
                for position, (layout, mapping, budget) in enumerate(methods, 1):
                    process.stdin.write(f"{layout} {mapping} {budget} {events} {warmup} {offset}\n")
                    process.stdin.flush()
                    line = process.stdout.readline()
                    metrics = next(csv.reader([line]))
                    if len(metrics) != 10:
                        raise RuntimeError(f"Malformed benchmark output: {line!r}")
                    checksums.add(tuple(metrics[6:8]))
                    writer.writerow((lib, profile, block, position, layout, mapping, budget, events,
                                     warmup, offset, cpu, binary_hash, axes_hash, *metrics))
                if len(checksums) != 1:
                    raise RuntimeError(f"Checksum discrepancy: {lib}/{profile}/{block}")
                file.flush()
            process.stdin.close()
            if process.wait():
                raise RuntimeError(f"Benchmark failed: {lib}/{profile}")
    temp.replace(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("build/real_bench"))
    parser.add_argument("--axes", type=Path, default=Path("build/real"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--library", choices=LIBRARIES)
    parser.add_argument("--profile", choices=PROFILES)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    args.out.mkdir(parents=True, exist_ok=True)
    for library in (args.library,) if args.library else LIBRARIES:
        for profile in (args.profile,) if args.profile else PROFILES:
            output = args.out / f"{library}-{profile}.csv"
            if output.exists():
                with output.open(newline="") as src:
                    record = next(csv.DictReader(src))
                if (record["binary_sha256"] != digest(args.binary) or
                        record["axes_sha256"] != digest(args.axes / f"{library}.axes") or
                        int(record["events"]) != (120_000 if args.pilot else PROTOCOL[1])):
                    raise ValueError(f"Existing trial provenance differs: {output}")
                print(f"Reused {output}", flush=True)
                continue
            run_group(args.binary.resolve(), args.axes / f"{library}.axes",
                      output, library, profile, cpu, args.pilot)
            print(f"Saved {output}", flush=True)


if __name__ == "__main__":
    main()
