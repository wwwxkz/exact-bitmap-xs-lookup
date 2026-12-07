#!/usr/bin/env python3
"""Match the tagged bitmap to XSBench's standard 17-million-event checksums."""

import argparse
import os
from pathlib import Path
import re
import resource
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stock", type=Path, default=Path("build/xsbench"))
    parser.add_argument("--candidate", type=Path, default=Path("build/bench"))
    parser.add_argument("--method", choices=("single", "compact"), default="single")
    parser.add_argument("--bins", type=int)
    parser.add_argument("--mapping", choices=("id", "cdf"), default="id")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    environment = {**os.environ, "OMP_NUM_THREADS": "1", "OMP_DYNAMIC": "FALSE", "LC_ALL": "C"}
    with args.output.open("x") as log:
        for size, expected in (("small", 945990), ("large", 952131)):
            stock = [str(args.stock.resolve()), "-s", size, "-t", "1", "-G", "hash",
                     "-m", "event"]
            bins = args.bins if args.bins is not None else (4096 if args.method == "single" else 8191)
            candidate = [str(args.candidate.resolve()), size, args.method, str(bins),
                         "11303", "17000000", "125000", "0", "uniform"]
            if args.mapping == "cdf":
                candidate.append("cdf")
            for command in (stock, candidate):
                log.write("$ " + " ".join(command) + "\n")
                log.flush()
                run = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                     env=environment, text=True, check=False)
                log.write(run.stdout)
                log.flush()
                run.check_returncode()
                if command is stock:
                    match = re.search(r"Verification checksum:\s*(\d+)\s+\(Valid\)", run.stdout)
                    if match is None or int(match[1]) != expected:
                        raise RuntimeError(f"Stock checksum failed for {size}")
                else:
                    checksum = int(run.stdout.strip().split(",")[1])
                    if checksum % 999983 != expected:
                        raise RuntimeError(f"Bitmap checksum failed for {size}")
            log.write(f"{size}: both modes match {expected} mod 999983\n\n")
            log.flush()
            print(f"Official event checksum matched for {size}: {expected}", flush=True)


if __name__ == "__main__":
    main()
