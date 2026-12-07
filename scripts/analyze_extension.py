#!/usr/bin/env python3
"""Validate extension records and generate the revised paper's tables and figure."""

import argparse
import csv
import json
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter, NullLocator
import numpy as np

from run_extension import (
    COMPACT, COMPACT_HALF, MAPPED_BITMAP, MAPPED_NARROW, NARROW_HALF, PROFILES,
    PROTOCOLS, SIZES, STOCK_BITMAP, STOCK_NARROW, configurations,
)


LABELS = {
    "uniform": "Uniform", "grid-skew": "Grid skew", "joint-skew": "Joint skew",
    "joint-hotspot": "One hotspot", "mixed-hotspot": "Mixed grids", "two-hotspots": "Two hotspots",
}
UNMAPPED_COMPACT = ("compact", 8191, "id")
UNMAPPED_HALF = ("compact", 4095, "id")


def paired(control, candidate, field):
    ratios = np.array([float(control[block][field]) / float(candidate[block][field])
                       for block in sorted(control)])
    picks = np.random.default_rng(340770).integers(0, len(ratios), (20_000, len(ratios)))
    bootstrap = np.median(ratios[picks], axis=1)
    return {
        "ratio": float(np.median(ratios)),
        "ci95": [float(value) for value in np.quantile(bootstrap, [0.025, 0.975])],
        "wins": int(np.sum(ratios > 1)),
        "blocks": len(ratios),
    }


def read_group(path, suite, size, profile):
    blocks, events, warmup = PROTOCOLS[suite]
    methods = configurations(suite, profile)
    group = 2 * PROFILES.index(profile) + SIZES.index(size)
    first = (120_000_000 if suite == "native" else 210_000_000) + group * 5_000_000
    records = {key: {} for key in methods}
    expected = {block: set() for block in range(1, blocks + 1)}
    positions = {block: set() for block in expected}
    hashes = set()
    with path.open(newline="") as source:
        for row in csv.DictReader(source):
            block, position = int(row["block"]), int(row["position"])
            configuration = (row["method"], int(row["bins"]), row["map"])
            if ((row["suite"], row["size"], row["profile"]) != (suite, size, profile)
                    or configuration not in records or block not in expected
                    or block in records[configuration]):
                raise ValueError(f"Unexpected or duplicate run: {row}")
            if (int(row["points"]), int(row["lookups"]), int(row["warmup"]), int(row["offset"])) != (
                11303, events, warmup, first + (block - 1) * events
            ):
                raise ValueError(f"Unexpected workload settings in {path}")
            if float(row["cpu_seconds"]) <= 0 or float(row["seconds"]) <= 0:
                raise ValueError(f"Invalid timing in {path}")
            records[configuration][block] = row
            expected[block].add((row["checksum"], row["warmup_checksum"]))
            positions[block].add(position)
            hashes.add(row["binary_sha256"])
    if (len(hashes) != 1 or any(len(checksums) != 1 for checksums in expected.values())
            or any(set(runs) != set(expected) for runs in records.values())
            or any(value != set(range(1, len(methods) + 1)) for value in positions.values())):
        raise ValueError(f"Incomplete or inconsistent data: {path}")
    return records, hashes.pop()


def parse_verification(path):
    census = {"profiles": {}, "fallback": {}}
    with path.open(newline="") as source:
        for record, *fields in csv.reader(source):
            if record == "extension_edges":
                census["edge_check_count"], census["map_join_count"] = map(int, fields)
            elif record == "extension_workload":
                size, profile, events, methods, knots = fields
                census["profiles"][f"{size}/{profile}"] = {
                    "events": int(events), "methods": int(methods), "knots": int(knots),
                }
            elif record == "extension_paths":
                size, profile, method, bins, coordinate_map, total, fallback = fields
                key = f"{size}/{profile}/{method}/{bins}/{coordinate_map}"
                census["fallback"][key] = {
                    "queries": int(total), "fallback": int(fallback),
                    "fallback_pct": 100 * int(fallback) / int(total),
                }
            else:
                raise ValueError(f"Unexpected extension verification record: {record}")
    if (set(census["profiles"]) != {f"{size}/{profile}" for size in SIZES for profile in PROFILES}
            or "edge_check_count" not in census):
        raise ValueError("Missing verification records")
    for stats in census["profiles"].values():
        if stats["events"] < 60_000 or stats["methods"] != 12 or stats["knots"] < 2_000_000:
            raise ValueError(f"Incomplete coverage: {stats}")
    census["events"] = sum(row["events"] for row in census["profiles"].values())
    census["channels"] = sum(row["events"] * row["methods"] * 5 for row in census["profiles"].values())
    census["brackets"] = sum(row["knots"] for row in census["profiles"].values())
    return census


def analyze(directory):
    results = {"verification": parse_verification(directory / "validation.csv")}
    for suite in PROTOCOLS:
        profiles = PROFILES if suite == "native" else ("joint-skew", "two-hotspots")
        hashes = set()
        results[suite] = {}
        for size in SIZES:
            for profile in profiles:
                file = directory / f"{suite}-{size}-{profile}.csv"
                records, digest = read_group(file, suite, size, profile)
                hashes.add(digest)
                contrasts = {
                    "map_bitmap": (STOCK_BITMAP, MAPPED_BITMAP),
                    "map_narrow": (STOCK_NARROW, MAPPED_NARROW),
                    "mapped_vs_narrow": (MAPPED_NARROW, MAPPED_BITMAP),
                    "mapped_vs_identity_narrow": (STOCK_NARROW, MAPPED_BITMAP),
                }
                if suite == "native":
                    if profile == "uniform":
                        contrasts.update(
                            compact_vs_bitmap=(STOCK_BITMAP, UNMAPPED_COMPACT),
                            half_vs_full=(STOCK_BITMAP, UNMAPPED_HALF),
                            half_vs_narrow=(("narrow", 8191, "id"), UNMAPPED_HALF),
                            plain_compact_vs_bitmap=(STOCK_BITMAP, ("mask16", 8191, "id")),
                        )
                    else:
                        contrasts.update(
                            compact_vs_bitmap=(MAPPED_BITMAP, COMPACT),
                            half_vs_full=(MAPPED_BITMAP, COMPACT_HALF),
                            half_vs_narrow=(NARROW_HALF, COMPACT_HALF),
                            half_vs_identity_narrow=(STOCK_NARROW, COMPACT_HALF),
                        )
                    if profile == "joint-skew":
                        contrasts["double_vs_single"] = (MAPPED_BITMAP, ("double", 4096, "cdf"))
                timing = {}
                for (method, bins, mapping), runs in records.items():
                    byte_counts = {int(run["index_bytes"]) for run in runs.values()}
                    expected_bytes = (bins * 8 if method in ("single", "double") else
                                      (bins + 1) * (2 if method == "narrow" else 4))
                    expected_bytes *= 68 if size == "small" else 355
                    expected_bytes += 49152 if mapping == "cdf" else 0
                    if byte_counts != {expected_bytes}:
                        raise ValueError(f"Incorrect directory footprint for {method}/{bins}/{mapping}")
                    timing[f"{method}/{bins}/{mapping}"] = {
                        "index_bytes": byte_counts.pop(),
                        "median_index_cpu_seconds": median(float(row["index_seconds"]) for row in runs.values()),
                        "median_million_events_per_CPU_second": median(
                            int(row["lookups"]) / float(row["cpu_seconds"]) / 1e6 for row in runs.values()),
                        "median_million_events_per_wall_second": median(
                            int(row["lookups"]) / float(row["seconds"]) / 1e6 for row in runs.values()),
                        "median_wall_over_cpu": median(
                            float(row["seconds"]) / float(row["cpu_seconds"]) for row in runs.values()),
                        "max_wall_over_cpu": max(
                            float(row["seconds"]) / float(row["cpu_seconds"]) for row in runs.values()),
                    }
                results[suite][f"{size}/{profile}"] = {
                    "timing": timing,
                    **{name: {"cpu": paired(records[baseline], records[candidate], "cpu_seconds"),
                              "wall": paired(records[baseline], records[candidate], "seconds")}
                       for name, (baseline, candidate) in contrasts.items()},
                }
        if len(hashes) != 1:
            raise ValueError(f"Multiple executable hashes for the {suite} extension")
    return results


def interval(stats):
    low, high = stats["ci95"]
    return rf"{stats['ratio']:.2f}\(\times\) [{low:.2f}, {high:.2f}]"


def write_latex(results, paper):
    out = ["% Generated from the extension timing and verification CSVs."]
    native, portable = results["native"], results["portable"]

    def command(name, value):
        out.append(rf"\newcommand{{\{name}}}{{{value}}}")

    map_rows = []
    compact_rows = []
    for size in SIZES:
        for profile in PROFILES:
            tag = f"{size}/{profile}"
            row = [size.title(), LABELS[profile]]
            for key in ("map_bitmap", "mapped_vs_narrow"):
                row.append(interval(native[tag][key]["cpu"]))
            row.append(f"{native[tag]['map_bitmap']['wall']['ratio']:.2f}")
            map_rows.append(" & ".join(row) + r" \\")
            if profile in ("uniform", "joint-skew", "joint-hotspot", "two-hotspots"):
                compact_rows.append(" & ".join([
                    size.title(), LABELS[profile],
                    interval(native[tag]["compact_vs_bitmap"]["cpu"]),
                    interval(native[tag]["half_vs_full"]["cpu"]),
                    interval(native[tag]["half_vs_narrow"]["cpu"]),
                ]) + r" \\")
    command("MappingTableRows", "\n".join(map_rows))
    command("ExtensionCompactRows", "\n".join(compact_rows))

    for size in SIZES:
        label = size.title()
        for profile, tag in (("joint-skew", "Skew"), ("joint-hotspot", "Hot"),
                             ("mixed-hotspot", "Mixed"), ("two-hotspots", "Held")):
            group = native[f"{size}/{profile}"]
            for name, key in (("Map", "map_bitmap"), ("AgainstNarrow", "mapped_vs_narrow"),
                              ("NarrowMap", "map_narrow"), ("CompactVsBitmap", "compact_vs_bitmap"),
                              ("HalfVsNarrow", "half_vs_narrow")):
                command(label + tag + name, f"{group[key]['cpu']['ratio']:.2f}")
            if profile in ("joint-skew", "two-hotspots"):
                group_v2 = portable[f"{size}/{profile}"]
                command(label + tag + "VTwoMap", f"{group_v2['map_bitmap']['cpu']['ratio']:.2f}")
                command(label + tag + "VTwoNarrow", f"{group_v2['mapped_vs_narrow']['cpu']['ratio']:.2f}")
            fallback = results["verification"]["fallback"]
            for end, mapping in (("Identity", "id"), ("Mapped", "cdf")):
                percent = fallback[f"{size}/{profile}/single/4096/{mapping}"]["fallback_pct"]
                command(label + tag + "Fallback" + end, rf"{percent:.2f}\%")
        uniform = native[f"{size}/uniform"]
        command(label + "UniformMap", f"{uniform['map_bitmap']['cpu']['ratio']:.2f}")
        command(label + "UniformCompact", f"{uniform['compact_vs_bitmap']['cpu']['ratio']:.2f}")
        skew = native[f"{size}/joint-skew"]
        command(label + "SkewDouble", f"{skew['double_vs_single']['cpu']['ratio']:.2f}")
        mapped = skew["timing"]["single/4096/cdf"]
        identity = skew["timing"]["single/4096/id"]
        command(label + "SkewMapPrep", f"{mapped['median_index_cpu_seconds']:.3f}")
        command(label + "SkewIdentityPrep", f"{identity['median_index_cpu_seconds']:.3f}")
        extra_setup = mapped["median_index_cpu_seconds"] - identity["median_index_cpu_seconds"]
        rate = "median_million_events_per_CPU_second"
        saved_per_event = (1 / identity[rate] - 1 / mapped[rate]) / 1e6
        threshold = (f"{max(0, extra_setup) / saved_per_event / 1000:.1f}"
                     if saved_per_event > 0 else r"\(\infty\)")
        command(label + "SkewBreakevenThousands", threshold)
    for name, key in (("ExtensionEvents", "events"), ("ExtensionChannels", "channels"),
                      ("ExtensionKnots", "brackets"), ("ExtensionEdgeTests", "edge_check_count"),
                      ("ExtensionMapJoins", "map_join_count")):
        command(name, f"{results['verification'][key]:,}".replace(",", r"\,"))
    (paper / "extension-results.tex").write_text("\n".join(out) + "\n")


def plot_fallback(results, paper):
    path = results["verification"]["fallback"]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.6, "pdf.fonttype": 42})
    fig, axes = plt.subplots(1, 2, figsize=(5.2, 2.65), sharey=True, layout="constrained")
    positions = np.arange(len(PROFILES))
    for ax, size in zip(axes, SIZES):
        for dy, mapping, label, marker, color in (
            (-0.14, "id", "Uniform coordinate", "s", "#754925"),
            (0.14, "cdf", "Fitted coordinate", "o", "#065f70"),
        ):
            rates = [path[f"{size}/{profile}/single/4096/{mapping}"]["fallback_pct"]
                     for profile in PROFILES]
            ax.plot(rates, positions + dy, color=color, marker=marker,
                    linestyle="none", markersize=4.4, label=label)
        ax.set(xscale="log", title=size.title(), xlabel="Microscopic lookups in fallback (%)",
               xlim=(0.55, 85), xticks=(1, 3, 10, 30, 60))
        ax.xaxis.set_major_formatter(FormatStrFormatter("%g"))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.grid(axis="x", color="0.86", linewidth=0.55)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_yticks(positions, [LABELS[key] for key in PROFILES])
    axes[0].invert_yaxis()
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncols=2, frameon=False)
    fig.savefig(paper / "Fig3.pdf", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("results/extension"))
    parser.add_argument("--paper", type=Path, default=Path("paper"))
    args = parser.parse_args()
    results = analyze(args.results)
    (args.results / "summary.json").write_text(json.dumps(results, indent=2, sort_keys=True) + "\n")
    write_latex(results, args.paper)
    plot_fallback(results, args.paper)


if __name__ == "__main__":
    main()
