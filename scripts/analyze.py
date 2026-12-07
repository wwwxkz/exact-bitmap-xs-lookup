#!/usr/bin/env python3
"""Validate the saved blocks and generate the manuscript's numbers and figures."""

import argparse
from collections import defaultdict
import csv
import json
import os
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter, NullLocator
import numpy as np

from run_benchmarks import PROTOCOLS, comparison_cases


SIZES = ("small", "large")
CANDIDATE = ("single", 4096)
RANK = ("rank", 4096)
PACKED = ("packed", 8192)
NARROW = ("narrow", 16383)
STOCK = ("official", 10000)
MAIN_ROWS = (
    (STOCK, "XSBench hash (default)"),
    (("official", 8192), "XSBench hash (matched)"),
    (PACKED, "Packed bounds"),
    (("branchless", 8192), "Packed bounds, branchless"),
    (NARROW, "Narrow bounds"),
    (RANK, "Bitmap, no duplicate tag"),
    (CANDIDATE, "Bitmap, one duplicate tag"),
)
PALETTE = {"single": "#065f70", "packed": "#8a4c1b", "narrow": "#45454f",
           "rank": "#83528d"}


def read_suite(directory, suite):
    blocks, events, warmup, initial_offset, _ = PROTOCOLS[suite]
    expected = {
        (block, size, profile, method, bins)
        for block in range(1, blocks + 1)
        for size, profile, methods in comparison_cases(suite)
        for method, bins in methods
    }
    rows = {}
    checksums = defaultdict(set)
    with (directory / f"{suite}.csv").open(newline="") as source:
        for row in csv.DictReader(source):
            block, bins = int(row["block"]), int(row["bins"])
            group = (block, row["size"], row["profile"])
            key = (*group, row["method"], bins)
            if key not in expected or key in rows or row["suite"] != suite:
                raise ValueError(f"Unexpected or repeated run in {suite}: {key}")
            actual = (int(row["points"]), int(row["lookups"]), int(row["warmup"]), int(row["offset"]))
            settings = (11303, events, warmup, initial_offset + (block - 1) * events)
            if actual != settings:
                raise ValueError(f"Unexpected run settings in {suite}: {actual} != {settings}")
            rows[key] = row
            checksums[group].add((row["checksum"], row["warmup_checksum"]))
    if rows.keys() != expected or any(len(values) != 1 for values in checksums.values()):
        raise ValueError(f"Incomplete blocks or checksum disagreement in {suite}")
    if len({row["binary_sha256"] for row in rows.values()}) != 1:
        raise ValueError(f"Benchmark executable changed during {suite}")
    return rows


def runs(rows, size, profile, configuration):
    return {block: row for (block, sz, pr, method, bins), row in rows.items()
            if (sz, pr) == (size, profile) and (method, bins) == configuration}


def describe(rows):
    indices = {int(row["index_bytes"]) for row in rows.values()}
    grids = {int(row["grid_bytes"]) for row in rows.values()}
    if len(indices) != 1 or len(grids) != 1:
        raise ValueError("Grid or index size changed within a configuration")
    times = [float(row["seconds"]) for row in rows.values()]
    rates = [int(row["lookups"]) / float(row["seconds"]) / 1e6 for row in rows.values()]
    return {
        "index_bytes": indices.pop(),
        "grid_bytes": grids.pop(),
        "M_events_per_s": median(rates),
        "rate_q25": float(np.quantile(rates, 0.25)),
        "rate_q75": float(np.quantile(rates, 0.75)),
        "median_seconds": median(times),
        "median_setup_s": median(float(row["setup_seconds"]) for row in rows.values()),
        "median_index_build_s": median(float(row["index_seconds"]) for row in rows.values()),
        "median_peak_rss_KiB": median(int(row["peak_rss_kib"]) for row in rows.values()),
        "median_wall_over_cpu": median(float(row["seconds"]) / float(row["cpu_seconds"])
                                       for row in rows.values()),
        "n": len(rates),
    }


def paired(baseline, candidate):
    if baseline.keys() != candidate.keys() or not baseline:
        raise ValueError("Pairing requires the same complete block IDs")
    blocks = sorted(baseline)
    ratios = np.array([float(baseline[i]["seconds"]) / float(candidate[i]["seconds"])
                       for i in blocks])
    cpu = [float(baseline[i]["cpu_seconds"]) / float(candidate[i]["cpu_seconds"])
           for i in blocks]
    selections = np.random.default_rng(48900).integers(0, len(blocks), size=(20000, len(blocks)))
    bootstrap = np.median(ratios[selections], axis=1)
    return {
        "speedup": float(np.median(ratios)),
        "ci95": [float(item) for item in np.quantile(bootstrap, [0.025, 0.975])],
        "cpu_speedup": median(cpu),
        "wins": int(np.count_nonzero(ratios > 1)),
        "n": len(blocks),
    }


def validation(path):
    edge_count = macro_events = channel_comparisons = brackets = 0
    results = {"paths": {}}
    with path.open(newline="") as source:
        for tag, *fields in csv.reader(source):
            if tag == "edge_cases":
                edge_count = int(fields[1])
            elif tag == "workload":
                events, methods, tested_knots = map(int, fields[2:])
                macro_events += events
                channel_comparisons += events * methods * 5
                brackets += tested_knots
            elif tag == "paths":
                size, profile, method = fields[:3]
                bins, micros, fallback, occupied, duplicate_cell, fallback_bins, duplicate_bins = map(
                    int, fields[3:])
                total_entries = bins * (68 if size == "small" else 355)
                results["paths"][f"{size}/{profile}/{method}"] = {
                    "microscopic_queries": micros,
                    "fallback_pct": 100 * fallback / micros,
                    "occupied_nonfallback_pct": 100 * occupied / micros,
                    "dup_cell_nonfallback_pct": 100 * duplicate_cell / micros,
                    "fallback_bins_pct": 100 * fallback_bins / total_entries,
                    "duplicate_bins_pct": 100 * duplicate_bins / total_entries,
                }
            else:
                raise ValueError(f"Unrecognized validation record {tag!r}")
    if not edge_count or not brackets or len(results["paths"]) != 12:
        raise ValueError("Validation records are incomplete")
    results.update(
        edge_cases=edge_count, bracket_comparisons=brackets,
        macro_events=macro_events, channel_comparisons=channel_comparisons,
    )
    return results


def predict_fallback(profile, bins=4096, points=11303):
    boundaries = np.arange(32 * bins + 1) / (32 * bins)
    grid_cdf = boundaries if profile == "uniform" else boundaries ** 0.25
    query_cdf = grid_cdf if profile == "joint-skew" else boundaries
    rates = (points * np.diff(grid_cdf)).reshape(bins, 32)
    clean = np.exp(np.sum(np.log1p(rates) - rates, axis=1))
    representable = clean * (1 + np.sum(rates**2 / (2 * (1 + rates)), axis=1))
    coarse_weights = np.diff(query_cdf[::32])
    return {"plain_pct": float(100 * np.dot(coarse_weights, 1 - clean)),
            "tagged_pct": float(100 * np.dot(coarse_weights, 1 - representable))}


def analyze(directory):
    raw = {suite: read_suite(directory, suite) for suite in PROTOCOLS}
    native = {
        next(iter(rows.values()))["binary_sha256"]
        for suite, rows in raw.items() if suite != "portable"
    }
    if len(native) != 1:
        raise ValueError("Native suites were collected with different executables")
    results = {"descriptive": {}, "paired": {}, "validation": validation(directory / "validation.csv")}
    results["fallback_prediction"] = {
        profile: predict_fallback(profile) for profile in ("uniform", "grid-skew", "joint-skew")
    }
    for suite, rows in raw.items():
        for size, profile, methods in comparison_cases(suite):
            prefix = f"{suite}/{size}/{profile}/"
            reference = runs(rows, size, profile, CANDIDATE)
            for configuration in methods:
                method, bins = configuration
                key = prefix + f"{method}/{bins}"
                samples = runs(rows, size, profile, configuration)
                results["descriptive"][key] = describe(samples)
                if configuration != CANDIDATE and suite != "sweep":
                    results["paired"][key] = paired(samples, reference)
            if suite == "skew":
                results["paired"][prefix + "packed_over_rank"] = paired(
                    runs(rows, size, profile, PACKED), runs(rows, size, profile, RANK))
    for size in SIZES:
        rows = raw["main"]
        results["paired"][f"main/{size}/uniform/packed_over_rank"] = paired(
            runs(rows, size, "uniform", PACKED), runs(rows, size, "uniform", RANK))
    return results


def paired_label(pair):
    lo, hi = pair["ci95"]
    return rf"{pair['speedup']:.2f}\(\times\) [{lo:.2f}, {hi:.2f}]"


def write_latex(results, directory):
    d, p, validation = (results[key] for key in ("descriptive", "paired", "validation"))
    lines = ["% Generated from raw benchmark CSV files by scripts/analyze.py."]

    def command(name, value):
        lines.append(rf"\newcommand{{\{name}}}{{{value}}}")

    main_table = []
    for (method, bins), name in MAIN_ROWS:
        cells = [name]
        for size in SIZES:
            value = d[f"main/{size}/uniform/{method}/{bins}"]
            cells.extend([f"{value['index_bytes'] / 2**20:.3f}",
                          f"{value['M_events_per_s']:.3f}"])
        main_table.append(" & ".join(cells) + r" \\")
    command("MainTableRows", "\n".join(main_table))

    paths = validation["paths"]
    stress_table = []
    for size in SIZES:
        for profile, label in (("uniform", "Uniform"), ("grid-skew", "Skewed grid"),
                               ("joint-skew", "Joint skew")):
            rank = paths[f"{size}/{profile}/rank"]["fallback_pct"]
            single = paths[f"{size}/{profile}/single"]["fallback_pct"]
            key = "main" if profile == "uniform" else "skew"
            paired_narrow = p[f"{key}/{size}/{profile}/narrow/16383"]
            stress_table.append(
                f"{size.title()} & {label} & {rank:.2f} & {single:.2f} & {paired_label(paired_narrow)} " + r"\\"
            )
    command("StressTableRows", "\n".join(stress_table))
    for profile, label in (("grid-skew", "GridSkew"), ("joint-skew", "JointSkew")):
        prediction = results["fallback_prediction"][profile]["tagged_pct"]
        command(label + "FallbackPrediction", rf"{prediction:.2f}\%")

    for size in SIZES:
        label = size.title()
        for comparator, (method, bins) in (("Stock", STOCK), ("Packed", PACKED),
                                            ("Narrow", NARROW), ("Rank", RANK)):
            key = f"main/{size}/uniform/{method}/{bins}"
            value = p[key]
            command(label + comparator + "Speed", f"{value['speedup']:.2f}")
            command(label + comparator + "Interval", ", ".join(f"{item:.2f}" for item in value["ci95"]))
            command(label + comparator + "Wins", value["wins"])
            command(label + comparator + "CPU", f"{value['cpu_speedup']:.2f}")
        single = d[f"main/{size}/uniform/single/4096"]
        stock = d[f"main/{size}/uniform/official/10000"]
        narrow = d[f"main/{size}/uniform/narrow/16383"]
        command(label + "BitmapSetup", f"{single['median_setup_s']:.3f}")
        command(label + "BitmapBuild", f"{single['median_index_build_s']:.3f}")
        command(label + "StockSetup", f"{stock['median_setup_s']:.3f}")
        command(label + "NarrowSetup", f"{narrow['median_setup_s']:.3f}")
        command(label + "Rate", f"{single['M_events_per_s']:.3f}")
        for comparator, (method, bins) in (("Stock", STOCK), ("Narrow", NARROW)):
            pair = p[f"portable/{size}/uniform/{method}/{bins}"]
            command(label + "VTwo" + comparator, f"{pair['speedup']:.2f}")
            command(label + "VTwo" + comparator + "Interval",
                    ", ".join(f"{item:.2f}" for item in pair["ci95"]))
        exact_comparisons = paths[f"{size}/uniform/single"]["occupied_nonfallback_pct"]
        duplicate_comparisons = paths[f"{size}/uniform/single"]["dup_cell_nonfallback_pct"]
        command(label + "ExactComparisonPercent", rf"{exact_comparisons:.2f}\%")
        command(label + "DuplicateComparisonPercent", rf"{duplicate_comparisons:.2f}\%")

    for suffix, key in (("MacroEvents", "macro_events"), ("ChannelTests", "channel_comparisons"),
                         ("BracketTests", "bracket_comparisons"), ("EdgeTests", "edge_cases")):
        command(suffix, f"{validation[key]:,}".replace(",", r"\,"))
    for size, method, bins, label in (
        ("small", "union", 1, "Union"), ("small", "nuclide", 1, "SmallBinary"),
        ("large", "nuclide", 1, "LargeBinary"), ("large", "packed", 16384, "LargeWidePacked"),
        ("large", "official", 20000, "LargeWideStock"),
        ("small", "fused", 4096, "SmallFused"), ("large", "fused", 4096, "LargeFused"),
    ):
        key = f"context/{size}/uniform/{method}/{bins}"
        command(label + "ContextRate", f"{d[key]['M_events_per_s']:.3f}")
        command(label + "ContextMiB", f"{d[key]['index_bytes'] / 2**20:.2f}")
        command(label + "ContextSpeed", f"{p[key]['speedup']:.2f}")
    (directory / "reported-results.tex").write_text("\n".join(lines) + "\n")


def save_figure(fig, path):
    fig.savefig(path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def plot_sweep(results, directory):
    descriptive = results["descriptive"]
    fig, axes = plt.subplots(1, 2, figsize=(5.25, 2.40), layout="constrained")
    for ax, size in zip(axes, SIZES):
        for method, label, marker, linestyle in (
            ("single", "Bitmap + tag", "o", "-"), ("narrow", "Narrow bounds", "^", "--"),
            ("packed", "Packed bounds", "s", ":"),
        ):
            values = sorted(
                (value for key, value in descriptive.items()
                 if key.startswith(f"sweep/{size}/uniform/{method}/")),
                key=lambda value: value["index_bytes"],
            )
            x = [value["index_bytes"] / 2**20 for value in values]
            y = np.array([value["M_events_per_s"] for value in values])
            low = np.array([value["rate_q25"] for value in values])
            high = np.array([value["rate_q75"] for value in values])
            ax.errorbar(x, y, yerr=[y - low, high - y], marker=marker, markersize=3.8,
                        linestyle=linestyle, color=PALETTE[method], label=label, capsize=2)
        ax.axvline(x[2], color="0.72", linewidth=0.7, zorder=0)
        ax.set(xscale="log", title=size.title(), xlabel="Index size (MiB)", xticks=x)
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.2g"))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.grid(axis="y", color="0.88", linewidth=0.55)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Million macroscopic lookups/s")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncols=3, frameon=False)
    save_figure(fig, directory / "Fig1.pdf")


def plot_profiles(results, directory):
    p, stats = results["paired"], results["validation"]["paths"]
    profiles = ("uniform", "grid-skew", "joint-skew")
    positions = np.arange(6)
    fig, axes = plt.subplots(1, 2, figsize=(5.25, 2.45), layout="constrained",
                             sharey=True, width_ratios=[1.12, 1.0])
    for offset, (comparator, method, bins, color, marker) in zip(
        (-0.11, 0.11),
        (("vs. packed", "packed", 8192, PALETTE["packed"], "s"),
         ("vs. narrow", "narrow", 16383, PALETTE["narrow"], "^")),
    ):
        pairs = [p[f"{'main' if profile == 'uniform' else 'skew'}/{size}/{profile}/{method}/{bins}"]
                 for size in SIZES for profile in profiles]
        rate = np.array([pair["speedup"] for pair in pairs])
        lo, hi = np.array([pair["ci95"] for pair in pairs]).T
        axes[0].errorbar(rate, positions + offset, xerr=[rate - lo, hi - rate],
                         linestyle="none", marker=marker, markersize=4, capsize=2,
                         color=color, label=comparator)
    for offset, method, label, marker in (
        (-0.11, "rank", "No tag", "o"), (0.11, "single", "One tag", "d")
    ):
        values = [stats[f"{size}/{profile}/{method}"]["fallback_pct"]
                  for size in SIZES for profile in profiles]
        axes[1].plot(values, positions + offset, marker, markersize=4,
                     color=PALETTE[method], label=label)
    axes[0].axvline(1, color="0.5", linewidth=0.8)
    axes[0].set_xlabel("Bitmap + tag speedup")
    axes[1].set(xscale="log", xlabel="Microscopic queries in fallback (%)",
                xlim=(0.73, 58), xticks=(1, 3, 10, 30, 50))
    axes[1].xaxis.set_major_formatter(FormatStrFormatter("%g"))
    axes[1].xaxis.set_minor_locator(NullLocator())
    axes[0].set_yticks(positions,
                      ["Small, uniform", "Small, skewed grid", "Small, joint skew",
                       "Large, uniform", "Large, skewed grid", "Large, joint skew"])
    axes[0].invert_yaxis()
    for ax in axes:
        ax.grid(axis="x", color="0.87", linewidth=0.55)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01), ncols=2,
                  frameon=False, borderaxespad=0.0, handletextpad=0.2,
                  columnspacing=0.7, handlelength=1.2)
    save_figure(fig, directory / "Fig2.pdf")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("results"))
    parser.add_argument("--paper", type=Path, default=Path("paper"))
    args = parser.parse_args()
    results = analyze(args.results)
    (args.results / "summary.json").write_text(json.dumps(results, indent=2, sort_keys=True) + "\n")
    write_latex(results, args.paper)
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 7.4, "pdf.fonttype": 42,
        "axes.titlesize": 8.5, "legend.fontsize": 6.8, "axes.unicode_minus": False,
    })
    os.environ.setdefault("SOURCE_DATE_EPOCH", "1796256000")
    plot_sweep(results, args.paper)
    plot_profiles(results, args.paper)


if __name__ == "__main__":
    main()
