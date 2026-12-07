#!/usr/bin/env python3
"""Run fixed, randomized blocks of single-thread XSBench proxy timings."""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import random
import resource
import subprocess
import time


DATA_FIELDS = (
    "seconds", "checksum", "warmup_checksum", "index_bytes", "fallback_bins",
    "duplicate_bins", "grid_bytes", "setup_seconds", "index_seconds",
    "cpu_seconds", "peak_rss_kib",
)
PROTOCOLS = {
    "main": (13, 750_000, 125_000, 60_000_000, 61207),
    "sweep": (5, 225_000, 75_000, 72_000_000, 47053),
    "skew": (7, 350_000, 100_000, 75_000_000, 12961),
    "portable": (7, 350_000, 100_000, 80_000_000, 15731),
    "context": (5, 350_000, 100_000, 85_000_000, 20249),
}


def comparison_cases(suite):
    primary = ("single", 4096)
    compact = ("packed", 8192)
    narrow = ("narrow", 16383)
    stock = ("official", 10000)
    sizes = ("small", "large")
    if suite == "main":
        methods = (stock, ("official", 8192), compact, narrow, ("branchless", 8192),
                   ("rank", 4096), primary)
        return [(size, "uniform", methods) for size in sizes]
    if suite == "sweep":
        methods = [
            configuration
            for bins in (1024, 2048, 4096, 8192, 16384)
            for configuration in (("single", bins), ("packed", 2 * bins),
                                  ("narrow", 4 * bins - 1))
        ]
        return [(size, "uniform", methods) for size in sizes]
    if suite == "skew":
        methods = (compact, narrow, ("branchless", 8192), ("rank", 4096), primary)
        return [(size, profile, methods) for size in sizes
                for profile in ("grid-skew", "joint-skew")]
    if suite == "portable":
        return [(size, "uniform", (stock, compact, narrow, primary)) for size in sizes]
    return [
        ("small", "uniform", (("nuclide", 1), ("union", 1), ("fused", 4096), primary)),
        ("large", "uniform", (("nuclide", 1), ("packed", 16384), ("official", 20000),
                              ("fused", 4096), primary)),
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=PROTOCOLS)
    parser.add_argument("--binary", type=Path, default=Path("build/bench"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cpu", type=int)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    allowed = os.sched_getaffinity(0)
    cpu = min(allowed) if args.cpu is None else args.cpu
    if cpu not in allowed:
        parser.error(f"CPU {cpu} is outside the current affinity mask")
    os.sched_setaffinity(0, {cpu})

    blocks, events, warmup, initial_offset, seed = PROTOCOLS[args.suite]
    order = random.Random(seed)
    binary = args.binary.resolve()
    binary_hash = hashlib.sha256(binary.read_bytes()).hexdigest()
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OMP_DYNAMIC": "FALSE", "LC_ALL": "C"}
    cases = comparison_cases(args.suite)
    fields = ("suite", "block", "position", "size", "profile", "method", "bins",
              "points", "lookups", "warmup", "offset", "cpu", "unix_start", "binary_sha256")
    with args.output.open("x", newline="") as output:
        writer = csv.writer(output)
        writer.writerow((*fields, *DATA_FIELDS))
        for block in range(blocks):
            offset = initial_offset + block * events
            groups = list(cases)
            order.shuffle(groups)
            for size, profile, methods in groups:
                sequence = list(methods)
                order.shuffle(sequence)
                expected = None
                for position, (method, bins) in enumerate(sequence):
                    command = [str(binary), size, method, str(bins), "11303",
                               str(events), str(warmup), str(offset), profile]
                    started = time.time()
                    line = subprocess.check_output(command, env=env, text=True).strip()
                    data = next(csv.reader([line]))
                    if len(data) != len(DATA_FIELDS):
                        raise RuntimeError(f"Malformed benchmark output: {line!r}")
                    checksums = tuple(int(checksum) for checksum in data[1:3])
                    if expected is not None and checksums != expected:
                        raise RuntimeError(f"Checksum disagreement in {command}: {checksums} vs {expected}")
                    expected = checksums
                    writer.writerow((args.suite, block + 1, position + 1, size, profile,
                                     method, bins, 11303, events, warmup, offset, cpu,
                                     f"{started:.6f}", binary_hash, *data))
                    output.flush()
            print(f"{args.suite}: block {block + 1}/{blocks}", flush=True)


if __name__ == "__main__":
    main()
