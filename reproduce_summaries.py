"""Reproduce the manuscript's coal screening and paired caliper summaries."""

import argparse
import csv
import json
import os
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent
RESULT_FILES = (
    "candidate_intervals.csv",
    "threshold_sensitivity.csv",
    "paired_caliper_results.csv",
    "blamore_1_depth_comparison.csv",
    "reproduction_summary.json",
)


def load_las(path):
    curves = {}
    records = []
    section = ""
    with path.open(encoding="latin1") as stream:
        for line in stream:
            line = line.strip()
            if line.startswith("~"):
                section = line[1].upper()
            elif line and not line.startswith("#"):
                if section == "C":
                    mnemonic, _ = line.split(".", 1)
                    curves[mnemonic.strip().upper()] = None
                elif section == "A":
                    records.append(line.split())
    values = np.array(records, dtype=float)
    values[values == -999.25] = np.nan
    return dict(zip(curves, values.T, strict=True))


def screen(log, density_cutoff, min_thickness, settings):
    depth = next(iter(log.values()))
    step = round(float(np.median(np.diff(depth))), 4)
    if step <= 0:
        raise ValueError("Expected an increasing depth axis.")
    indices = np.flatnonzero(log["RHOB"] < density_cutoff)
    breaks = (np.diff(indices) != 1) | (np.diff(depth[indices]) > step + 1e-5)
    candidates = []
    for run in np.split(indices, np.flatnonzero(breaks) + 1):
        if not len(run) or len(run) * step < min_thickness:
            continue
        top, base = depth[run[[0, -1]]]
        window = settings["adjacent_window_m"]
        masks = (run, (depth >= top - window) & (depth < top),
                 (depth > base) & (depth <= base + window))
        if min(np.isfinite(log["CALI"][mask]).sum() for mask in masks) >= settings["min_caliper_samples_per_zone"]:
            candidates.append((round(float(top), 4), round(float(base), 4)))
    return candidates


def caliper_means(log, top, base, window, minimum):
    depth = next(iter(log.values()))
    masks = (
        (depth >= top - 1e-5) & (depth <= base + 1e-5),
        (depth >= top - window) & (depth < top - 1e-5),
        (depth > base + 1e-5) & (depth <= base + window),
    )
    caliper = log["CALI"]
    samples = [caliper[mask & np.isfinite(caliper)] for mask in masks]
    if min(map(len, samples)) < minimum:
        raise ValueError(f"Insufficient caliper coverage at {top} to {base} m.")
    return [float(sample.mean()) for sample in samples]


def exact_signed_rank(contrasts):
    contrasts = np.round(contrasts, 10)
    contrasts = contrasts[contrasts != 0]
    count = len(contrasts)
    if count == 0:
        return 0, 0.0, 1.0, 0.0
    absolute = np.abs(contrasts)
    ranks = np.array([1 + sum(absolute < value) + (sum(absolute == value) - 1) / 2
                      for value in absolute])
    positive = float(sum(ranks[contrasts > 0]))
    total = float(sum(ranks))
    observed = abs(2 * positive - total)
    probability = sum(abs(np.dot(signs, ranks)) >= observed - 1e-10
                      for signs in product((-1, 1), repeat=count)) / 2 ** count
    return count, positive, float(probability), (2 * positive - total) / total


def paired_results(by_well, minimums):
    rows = []
    for minimum in minimums:
        contrasts = []
        for means in by_well.values():
            if len(means) >= minimum:
                matrix = np.array(means)
                contrasts.append(np.median(matrix[:, :1] - matrix[:, 1:], axis=0))
        matrix = np.vstack(contrasts)
        tests = [exact_signed_rank(column) for column in matrix.T]
        raw = np.array([test[2] for test in tests])
        order = np.argsort(raw)
        adjusted = np.empty(2)
        adjusted[order] = np.minimum(1, np.maximum.accumulate(raw[order] * [2, 1]))
        for col, comparison in enumerate(("candidate_minus_roof", "candidate_minus_floor")):
            count, rank_sum, probability, effect = tests[col]
            rows.append((minimum, comparison, len(matrix), count,
                         round(float(np.median(matrix[:, col])), 8),
                         int((matrix[:, col] > 0).sum()), rank_sum,
                         probability, float(adjusted[col]), round(effect, 8)))
    return rows


def blamore_overlaps(picks):
    references = {"completion_report": [], "published_appraisal": []}
    with (ROOT / "blamore_1_reference_intervals.csv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            references[row["source"]].append((float(row["top_m"]), float(row["base_m"])))
    rows = []
    for well, top, base, *_ in picks:
        if well != "Blamore 1":
            continue
        row = [top, base]
        for intervals in references.values():
            matches = [(start, end, min(base, end) - max(top, start))
                       for start, end in intervals if min(base, end) > max(top, start)]
            overlap = sum(length for _, _, length in matches)
            fraction = overlap / (base - top) if matches else 0
            row.extend(("; ".join(f"{start:g}-{end:g}" for start, end, _ in matches),
                        round(overlap, 4), round(fraction, 4)))
        rows.append(row)
    return rows


def write_csv(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def reproduce(las_root, output_dir):
    settings = json.loads((ROOT / "study_settings.json").read_text(encoding="utf-8"))
    with (ROOT / "well_manifest.csv").open(encoding="utf-8", newline="") as stream:
        expected_files = {row["las_filename"] for row in csv.DictReader(stream)}
    found = sorted(path for path in las_root.rglob("*") if path.suffix.lower() == ".las")
    actual_files = {path.name for path in found}
    if actual_files != expected_files or len(found) != len(expected_files):
        raise ValueError(
            f"Expected one LAS file per well in well_manifest.csv. "
            f"Missing: {sorted(expected_files - actual_files)}. "
            f"Unexpected: {sorted(actual_files - expected_files)}. Files found: {len(found)}."
        )

    logs = {}
    for path in found:
        log = load_las(path)
        if all(key in log and np.isfinite(log[key]).any() for key in ("RHOB", "CALI")):
            logs[path.stem] = log
    sensitivity = []
    for cutoff, thickness in product(settings["density_cutoffs_g_cm3"], settings["minimum_thicknesses_m"]):
        count = sum(len(screen(log, cutoff, thickness, settings)) for log in logs.values())
        sensitivity.append((cutoff, thickness, count))

    baseline = settings["baseline"]
    picks = []
    by_well = defaultdict(list)
    for well, log in logs.items():
        for top, base in screen(log, baseline["density_cutoff_g_cm3"], baseline["minimum_thickness_m"], settings):
            means = caliper_means(log, top, base, settings["adjacent_window_m"],
                                  settings["min_caliper_samples_per_zone"])
            by_well[well].append(means)
            picks.append((well, top, base, *(round(value, 8) for value in means)))

    paired = paired_results(by_well, settings["minimum_pairs_per_well"])
    overlaps = blamore_overlaps(picks)
    pooled = np.vstack(list(by_well.values()))
    summary = {
        "source_las_files": len(found),
        "eligible_wells": len(logs),
        "baseline_candidates": len(picks),
        "wells_with_baseline_candidates": len(by_well),
        "baseline_candidates_by_well": dict(sorted(Counter(row[0] for row in picks).items())),
        "sensitivity_candidate_count_range": [min(row[2] for row in sensitivity), max(row[2] for row in sensitivity)],
        "pooled_median_caliper_inches": dict(zip(("candidate", "roof", "floor"),
                                                np.median(pooled, axis=0).round(8).tolist())),
        "blamore_1": {
            "candidates": len(overlaps),
            "completion_report_overlap": sum(row[3] > 0 for row in overlaps),
            "published_appraisal_overlap": sum(row[6] > 0 for row in overlaps),
            "completion_report_full_overlap": sum(row[4] == 1 for row in overlaps),
            "published_appraisal_full_overlap": sum(row[7] == 1 for row in overlaps),
        },
    }

    output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(output_dir / RESULT_FILES[0],
              ("well", "top_md_m", "base_md_m", "candidate_caliper_in", "roof_caliper_in", "floor_caliper_in"), picks)
    write_csv(output_dir / RESULT_FILES[1],
              ("rhob_cutoff_g_cm3", "minimum_sampled_thickness_m", "candidate_count"), sensitivity)
    write_csv(output_dir / RESULT_FILES[2],
              ("minimum_pairs_per_well", "comparison", "eligible_wells", "nonzero_wells", "median_contrast_in",
               "positive_wells", "positive_rank_sum", "exact_p", "holm_adjusted_p", "rank_biserial"), paired)
    write_csv(output_dir / RESULT_FILES[3],
              ("las_top_md_m", "las_base_md_m", "wcr_table_8_matching_ranges_m", "wcr_overlap_m",
               "wcr_fraction_of_endpoint_span", "jones_2011_app_2_matching_ranges_md_m",
               "appraisal_overlap_m", "appraisal_fraction_of_endpoint_span"), overlaps)
    (output_dir / RESULT_FILES[4]).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--las-dir", type=Path, default=Path(os.environ.get("CBM_LAS_ROOT", ROOT / "las")))
    parser.add_argument("--output-dir", type=Path, default=ROOT / "outputs")
    parser.add_argument("--verify", action="store_true", help="Compare regenerated tables with the repository reference outputs.")
    args = parser.parse_args()
    if args.verify and args.output_dir.resolve() == ROOT:
        parser.error("--verify requires an output directory separate from the bundled reference outputs.")
    summary = reproduce(args.las_dir, args.output_dir)
    print(json.dumps(summary, indent=2))
    if args.verify:
        mismatches = [name for name in RESULT_FILES
                      if (args.output_dir / name).read_text(encoding="utf-8") != (ROOT / name).read_text(encoding="utf-8")]
        if mismatches:
            raise SystemExit(f"Reference output mismatch: {', '.join(mismatches)}")
        print(f"Verified {len(RESULT_FILES)} reference outputs.")


if __name__ == "__main__":
    main()
