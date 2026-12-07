#!/usr/bin/env python3
"""Validate paired evaluated-grid records and generate the manuscript supplement."""

import argparse
import csv
import json
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from run_real import FIELDS, FULL, LIBRARIES, PROFILES, PROTOCOL, TRIALS


PANELS = ("fendl", "endf", "endf0")
NAMES = {"fendl": "FENDL-3.1d", "endf": "ENDF/B-VIII.0",
         "endf0": "ENDF/B-VIII.0 (0 K)"}
PROFILE_NAMES = {"log-uniform": "Log-uniform", "bands": "Three bands", "midrange": "Midrange"}
BASE = ("bounds32", "log", 100)
WIDE = ("bitmap64", "cdf", 100)
MIXED = ("mixed_bitmap", "cdf", 100)
NARROW = ("mixed16", "cdf", 100)
HALF_MIXED = ("mixed_bitmap", "cdf", 50)
MAP_BYTES = 49152


def paired(a, b, field):
    ratios = np.array([float(a[k][field]) / float(b[k][field]) for k in sorted(a)])
    bootstrap = np.random.default_rng(86413).integers(0, len(ratios), (20000, len(ratios)))
    median_draws = np.median(ratios[bootstrap], axis=1)
    return {"median": float(np.median(ratios)),
            "ci95": [float(x) for x in np.quantile(median_draws, [0.025, 0.975])],
            "wins": int(np.sum(ratios > 1))}


def footprint(layout, bins, nuclides, long):
    rows = (bins + 31) // 32 + 1
    if layout == "bounds32":
        return 4 * (bins + 1) * nuclides
    if layout == "bitmap64":
        return 8 * bins * nuclides
    item = 4 if layout.endswith("bitmap") else 2
    anchors = 4 * rows * (long if layout.startswith("mixed") else nuclides)
    columns = 4 * nuclides if layout.startswith("mixed") and long else 0
    return item * bins * nuclides + anchors + columns


def read_manifests(directory):
    panels = {}
    for library in PANELS:
        with (directory / f"{library}-manifest.csv").open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        if len(rows) != 18 or any(row["library"] != library for row in rows):
            raise ValueError(f"Unexpected manifest {library}")
        lengths = [(int(row["points"]), row["isotope"]) for row in rows]
        panels[library] = {"nuclides": len(rows), "points": sum(n for n, _ in lengths),
                           "min": min(lengths)[0], "max": max(lengths)[0], "max_nuclide": max(lengths)[1],
                           "long": sum(n > 65535 for n, _ in lengths),
                           "repeated": sum(int(row["repeated"]) for row in rows),
                           "temperature": rows[0]["temperature"]}
    return panels


def read_group(directory, library, profile, panel):
    blocks, events, warmup, seed = PROTOCOL
    group = 3 * LIBRARIES.index(library) + PROFILES.index(profile)
    expected_blocks = set(range(1, blocks + 1))
    trials = {key: {} for key in TRIALS}
    checks = {j: set() for j in expected_blocks}
    ordinal = {j: set() for j in expected_blocks}
    hashes = set()
    with (directory / f"{library}-{profile}.csv").open(newline="") as stream:
        reader = csv.DictReader(stream)
        if tuple(reader.fieldnames) != FIELDS:
            raise ValueError("Unrecognized evaluated-grid timing schema")
        for row in reader:
            block = int(row["block"])
            method = (row["layout"], row["mapping"], int(row["budget_percent"]))
            if ((row["library"], row["profile"]) != (library, profile) or method not in trials or
                block not in expected_blocks or block in trials[method] or
                (int(row["events"]), int(row["warmup"]), int(row["offset"])) !=
                (events, warmup, seed + 10_000_000 * group + (block - 1) * events)):
                raise ValueError(f"Unexpected trial {row}")
            bins, size, map_bytes = (int(row[x]) for x in ("bins", "index_bytes", "map_bytes"))
            n, long = panel["nuclides"], panel["long"]
            budget = footprint("bounds32", 8000, n, long) * method[2] // 100
            if (map_bytes != (MAP_BYTES if method[1] == "cdf" else 0) or
                size != footprint(method[0], bins, n, long) or size + map_bytes > budget or
                footprint(method[0], bins + 1, n, long) + map_bytes <= budget):
                raise ValueError(f"Invalid auxiliary memory accounting {row}")
            trials[method][block] = row
            checks[block].add((row["checksum"], row["warmup_checksum"]))
            ordinal[block].add(int(row["order"]))
            hashes.add((row["binary_sha256"], row["axes_sha256"]))
    if (len(hashes) != 1 or any(set(rows) != expected_blocks for rows in trials.values()) or
        any(len(x) != 1 for x in checks.values()) or
        any(x != set(range(1, len(TRIALS) + 1)) for x in ordinal.values())):
        raise ValueError(f"Incomplete pairing in {library}/{profile}")
    summary = {}
    for method, rows in trials.items():
        first = rows[1]
        summary["/".join(map(str, method))] = {
            "vs_full_log_bounds_cpu": paired(trials[BASE], rows, "cpu_seconds"),
            "vs_full_log_bounds_wall": paired(trials[BASE], rows, "wall_seconds"),
            "vs_matched_global_bounds_cpu": paired(trials["bounds32", method[1], method[2]],
                                                   rows, "cpu_seconds"),
            "bins": int(first["bins"]), "directory_bytes": int(first["index_bytes"]),
            "map_bytes": int(first["map_bytes"]),
            "escape_entries": int(first["escape_bins"]),
            "collision_entries": int(first["collision_bins"]),
            "median_setup_cpu_seconds": median(float(r["setup_cpu_seconds"]) for r in rows.values()),
            "median_Mevents_per_second_cpu": median(events / float(r["cpu_seconds"]) / 1e6
                                                     for r in rows.values()),
        }
        if method[0] == "mixed_bitmap":
            summary["/".join(map(str, method))]["vs_matched_mixed16_cpu"] = paired(
                trials["mixed16", method[1], method[2]], rows, "cpu_seconds")
    return summary, hashes.pop()


def read_validation(directory, panels):
    summaries = {}
    checks = outputs = 0
    for library in PANELS:
        entries = {}
        with (directory / f"{library}-verify.csv").open(newline="") as stream:
            for profile, layout, mapping, ranks, events, micros, fallback, escape in csv.reader(stream):
                ranks, events, micros, fallback, escape = map(int, (ranks, events, micros, fallback, escape))
                key = f"{layout}/{mapping}/100"
                panel = panels[library]
                if (profile != "bands" or key in entries or ranks != 3 * panel["points"] or
                    events != 20000 or micros != events * panel["nuclides"] or
                    not 0 <= escape <= fallback <= micros):
                    raise ValueError(f"Unexpected validation row for {library}: {key}")
                entries[key] = {"fallback_percent": 100 * fallback / micros,
                                "escape_percent": 100 * escape / micros}
                checks += ranks
                outputs += events * 5
        if set(entries) != {"/".join(map(str, key)) for key in FULL}:
            raise ValueError(f"Missing validation matrices for {library}")
        summaries[library] = entries
    with (directory / "overflow.csv").open(newline="") as stream:
        overflow = {layout: (int(checks), int(escaped)) for name, layout, checks, escaped in
                    csv.reader(stream) if name == "overflow"}
    if len(overflow) != 4 or any(c < 600000 or e <= 0 for c, e in overflow.values()):
        raise ValueError("Incomplete overflow testing")
    return {"rank_comparisons": checks, "channel_comparisons": outputs, "paths": summaries,
            "overflow_comparisons": sum(c for c, _ in overflow.values())}


def interval(row):
    middle = row["median"]
    low, high = row["ci95"]
    return rf"{middle:.2f}\(\times\) [{low:.2f}, {high:.2f}]"


def write_workstation_table(groups, path):
    rows = []
    for library in LIBRARIES:
        for profile in PROFILES:
            group = groups[f"{library}/{profile}"]
            values = [NAMES[library], PROFILE_NAMES[profile]]
            values.extend(interval(group["/".join(map(str, key))]["vs_full_log_bounds_cpu"])
                          for key in (WIDE, MIXED, HALF_MIXED))
            rows.append(" & ".join(values) + r" \\")
    content = [
        r"\begin{table}[t]",
        r"\caption{Local WSL2 paired CPU-time speedups over full-budget 8\,000-bin log bounds. Each process used one pinned logical CPU; results use eleven paired blocks. Brackets give 95\% bootstrap intervals.}",
        r"\label{tab:real-rates-local}",
        r"\begin{tabular}{@{}llrrr@{}}",
        r"\toprule",
        r"Panel & Profile & Wide bitmap & Mixed (full) & Mixed (half)\\",
        r"\midrule",
        *rows,
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table}",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(content) + "\n")


def plot(groups, path):
    styles = [("bitmap64/cdf/100", "Wide bitmap", "#005b77", "o"),
              ("mixed_bitmap/cdf/100", "Mixed bitmap", "#8a4b1b", "s"),
              ("mixed16/cdf/100", "Mixed bounds", "#614375", "^")]
    fig, axes = plt.subplots(1, 2, figsize=(5.25, 2.25), sharey=True, layout="constrained")
    for ax, library in zip(axes, LIBRARIES):
        for i, (key, label, color, marker) in enumerate(styles):
            samples = [groups[f"{library}/{profile}"][key]["vs_full_log_bounds_cpu"]
                       for profile in PROFILES]
            values = np.array([row["median"] for row in samples])
            lo, hi = np.array([row["ci95"] for row in samples]).T
            y = np.arange(len(PROFILES)) + (i - 1) * 0.19
            ax.errorbar(values, y, xerr=[values - lo, hi - values], color=color, marker=marker,
                        linestyle="none", capsize=2, markersize=4, label=label)
        ax.axvline(1, linewidth=0.7, color="0.55")
        ax.set(title=NAMES[library], xlabel="CPU-time speedup")
        ax.grid(axis="x", alpha=0.24)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_yticks(range(len(PROFILES)), [PROFILE_NAMES[k] for k in PROFILES])
    axes[0].invert_yaxis()
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncols=3, frameon=False)
    fig.savefig(path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def write_tex(dataset, groups, validation, directory):
    lines = ["% Generated from evaluated-grid CSVs."]

    def macro(name, value):
        lines.append(rf"\newcommand{{\{name}}}{{{value}}}")

    def thousands(value):
        return f"{value:,}".replace(",", r"\,")

    table = []
    for library in PANELS:
        meta = dataset[library]
        table.append(" & ".join([NAMES[library], thousands(meta["min"]), thousands(meta["max"]),
                                  meta["max_nuclide"], str(meta["long"]),
                                  thousands(meta["points"])]) + r" \\")
    macro("RealDatasetRows", "\n".join(table))
    macro("RealRanks", thousands(validation["rank_comparisons"]))
    macro("RealChannels", thousands(validation["channel_comparisons"]))
    macro("RealOverflowChecks", thousands(validation["overflow_comparisons"]))
    table = []
    for library in LIBRARIES:
        for p in PROFILES:
            group = groups[f"{library}/{p}"]
            cells = [NAMES[library], PROFILE_NAMES[p]]
            for key in (WIDE, MIXED, HALF_MIXED):
                cells.append(interval(group["/".join(map(str, key))]["vs_full_log_bounds_cpu"]))
            table.append(" & ".join(cells) + r" \\")
    macro("RealPerformanceRows", "\n".join(table))
    for library, name in (("fendl", "Fendl"), ("endf", "Endf")):
        for budget, label in ((50, "Half"), (100, "Full")):
            result = groups[f"{library}/midrange"][f"mixed_bitmap/cdf/{budget}"]
            macro(f"Real{name}{label}VsMixedBounds", interval(result["vs_matched_mixed16_cpu"]))
    (directory / "real-results.tex").write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("results/real"))
    parser.add_argument("--paper", type=Path, default=Path("paper"))
    parser.add_argument("--workstation-table", type=Path)
    args = parser.parse_args()
    dataset = read_manifests(args.results)
    groups, binaries = {}, set()
    for library in LIBRARIES:
        axes = set()
        for profile in PROFILES:
            groups[f"{library}/{profile}"], (binary, axis) = read_group(
                args.results, library, profile, dataset[library])
            binaries.add(binary)
            axes.add(axis)
        if len(axes) != 1:
            raise ValueError("Grid axis digest changed between profiles")
    if len(binaries) != 1:
        raise ValueError("Executable digest changed in the evaluated-grid campaign")
    validation = read_validation(args.results, dataset)
    full = {"datasets": dataset, "timings": groups, "validation": validation}
    (args.results / "summary.json").write_text(json.dumps(full, indent=2, sort_keys=True) + "\n")
    args.paper.mkdir(parents=True, exist_ok=True)
    write_tex(dataset, groups, validation, args.paper)
    if args.workstation_table:
        write_workstation_table(groups, args.workstation_table)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "pdf.fonttype": 42})
    plot(groups, args.paper / "Fig4.pdf")


if __name__ == "__main__":
    main()
