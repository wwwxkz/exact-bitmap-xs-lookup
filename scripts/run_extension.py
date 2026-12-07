#!/usr/bin/env python3
"""Collect independent, randomized paired blocks for the revised paper."""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import random
import resource
import subprocess
import time

from run_benchmarks import DATA_FIELDS


SIZES = ("small", "large")
PROFILES = ("uniform", "grid-skew", "joint-skew", "joint-hotspot",
            "mixed-hotspot", "two-hotspots")
STOCK_BITMAP = ("single", 4096, "id")
STOCK_NARROW = ("narrow", 16383, "id")
MAPPED_BITMAP = ("single", 4096, "cdf")
MAPPED_NARROW = ("narrow", 16383, "cdf")
COMPACT = ("compact", 8191, "cdf")
COMPACT_HALF = ("compact", 4095, "cdf")
NARROW_HALF = ("narrow", 8191, "cdf")
PROTOCOLS = {"native": (11, 225_000, 60_000), "portable": (7, 180_000, 50_000)}
FIELDS = ("suite", "block", "position", "size", "profile", "method", "bins", "map",
          "points", "lookups", "warmup", "offset", "cpu", "unix_start", "binary_sha256",
          *DATA_FIELDS)


def configurations(suite, profile):
    basic = (STOCK_BITMAP, STOCK_NARROW, MAPPED_BITMAP, MAPPED_NARROW)
    if suite == "portable":
        return basic
    if profile == "uniform":
        return basic + (("compact", 8191, "id"), ("compact", 4095, "id"),
                        ("narrow", 8191, "id"), ("mask16", 8191, "id"))
    if profile == "joint-skew":
        return basic + (COMPACT, COMPACT_HALF, NARROW_HALF, ("double", 4096, "cdf"))
    return basic + (COMPACT, COMPACT_HALF, NARROW_HALF)


def run_group(suite, size, profile, binary, binary_hash, output, cpu, env):
    blocks, events, warmup = PROTOCOLS[suite]
    group = 2 * PROFILES.index(profile) + SIZES.index(size)
    initial = (120_000_000 if suite == "native" else 210_000_000) + group * 5_000_000
    order = random.Random(447773 + group + (500 if suite == "portable" else 0))
    partial = output.with_suffix(".partial")
    with partial.open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(FIELDS)
        with subprocess.Popen(
            [str(binary), "--batch", size, profile, "11303"],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, env=env,
        ) as bench:
            try:
                for block in range(1, blocks + 1):
                    methods = list(configurations(suite, profile))
                    order.shuffle(methods)
                    offset = initial + (block - 1) * events
                    checksums = None
                    for position, (method, bins, mapping) in enumerate(methods, 1):
                        started = time.time()
                        bench.stdin.write(f"{method} {bins} {events} {warmup} {offset} {mapping}\n")
                        bench.stdin.flush()
                        line = bench.stdout.readline()
                        values = next(csv.reader([line]))
                        if len(values) != len(DATA_FIELDS):
                            raise RuntimeError(f"Benchmark returned {line!r}, status {bench.poll()}")
                        if checksums is not None and values[1:3] != checksums:
                            raise RuntimeError(f"Checksum changed in {size}/{profile}/{block}")
                        checksums = values[1:3]
                        writer.writerow((suite, block, position, size, profile, method, bins, mapping,
                                         11303, events, warmup, offset, cpu, f"{started:.6f}",
                                         binary_hash, *values))
                    file.flush()
                bench.stdin.close()
                if bench.wait():
                    raise RuntimeError(f"Benchmark exited with status {bench.returncode}")
            except BaseException:
                bench.kill()
                raise
    partial.replace(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=PROTOCOLS)
    parser.add_argument("--binary", type=Path, default=Path("build/vnext/bench"))
    parser.add_argument("--output", type=Path, default=Path("results/extension"))
    parser.add_argument("--profile", choices=PROFILES)
    parser.add_argument("--size", choices=SIZES)
    parser.add_argument("--cpu", type=int)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    allowed = os.sched_getaffinity(0)
    cpu = min(allowed) if args.cpu is None else args.cpu
    if cpu not in allowed:
        parser.error(f"CPU {cpu} is outside the current affinity mask")
    os.sched_setaffinity(0, {cpu})
    binary = args.binary.resolve()
    binary_hash = hashlib.sha256(binary.read_bytes()).hexdigest()
    args.output.mkdir(parents=True, exist_ok=True)
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OMP_DYNAMIC": "FALSE", "LC_ALL": "C"}
    profiles = PROFILES if args.suite == "native" else ("joint-skew", "two-hotspots")
    for profile in (args.profile,) if args.profile else profiles:
        for size in (args.size,) if args.size else SIZES:
            output = args.output / f"{args.suite}-{size}-{profile}.csv"
            if output.exists():
                with output.open(newline="") as file:
                    existing = next(csv.DictReader(file))
                if existing["binary_sha256"] != binary_hash:
                    raise ValueError(f"Existing {output} was collected with a different executable")
                print(f"Reuse {output}", flush=True)
                continue
            print(f"Running {args.suite}/{size}/{profile}", flush=True)
            run_group(args.suite, size, profile, binary, binary_hash, output, cpu, env)
            print(f"Saved {output}", flush=True)


if __name__ == "__main__":
    main()
