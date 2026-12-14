"""Summarises the male-release suppression sweep made by suppression_sweep.sh.

    python3 analysis/summarise_suppression.py OUT_DIR [THRESHOLD]

Suppression on a day = 1 - (adult females with releases) / (adult females in the no-release
control with the same P and seed). For each run it reports the largest suppression, the day it
occurs and the number of days at or above THRESHOLD (default 0.9). It then gives, for each P, the
smallest release fraction X reaching the threshold in every seed, and the X at which the mean
peak suppression crosses the threshold (linear interpolation between grid values).

A control run is non-viable when its adult females fall below one before the last day: the
population dies out without releases, so suppression is not meaningful. Runs against such a control
are listed with viable_control = no, and a P whose controls are non-viable in every seed is
reported as non-viable rather than given a release fraction.

Writes OUT_DIR/suppression_runs.csv and OUT_DIR/suppression_by_P.csv, and prints both.
"""
import csv
import os
import re
import sys
from collections import defaultdict


def read_females(path):
    """Days, total adult females, and the first day with infected males (None if never)."""
    days, females, first_release = [], [], None
    with open(path) as f:
        next(f)
        for line in f:
            day, fem, fem_w, _, males_w = line.split()
            days.append(int(day))
            females.append(float(fem) + float(fem_w))
            if first_release is None and float(males_w) > 0:
                first_release = int(day)
    return days, females, first_release


def main():
    out_dir = sys.argv[1]
    threshold = float(sys.argv[2]) if len(sys.argv) > 2 else 0.9
    pattern = re.compile(r"P([\d.]+)_X([\d.]+)_s(\d+)$")

    runs = {}
    for name in os.listdir(out_dir):
        m = pattern.match(name)
        summary = os.path.join(out_dir, name, "summary.txt")
        if m and os.path.exists(summary):
            runs[(float(m[1]), float(m[2]), int(m[3]))] = read_females(summary)

    # Day the control's adult females first fall below one, or None if it persists.
    extinct_day = {}
    for (p, x, s), (days, fem, _) in runs.items():
        if x == 0:
            extinct_day[(p, s)] = next((d for d, f in zip(days, fem) if f < 1), None)

    rows = []
    for (p, x, s), (days, fem, release_day) in sorted(runs.items()):
        if x == 0 or (p, 0.0, s) not in runs:
            continue
        _, ctrl, _ = runs[(p, 0.0, s)]
        supp = [1 - f / c if c > 0 else 0.0 for f, c in zip(fem, ctrl)]
        best = max(range(len(supp)), key=supp.__getitem__)
        rows.append({
            "P": p, "X": x, "seed": s,
            "viable_control": "no" if extinct_day[(p, s)] is not None else "yes",
            "release_patches": round(x * 10201),
            "release_start": release_day,
            "control_females_at_release": round(ctrl[days.index(release_day)]),
            "peak_suppression": round(supp[best], 4),
            "peak_day": days[best],
            "days_at_or_above_threshold": sum(v >= threshold for v in supp),
        })

    with open(os.path.join(out_dir, "suppression_runs.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    by_px = defaultdict(list)
    for r in rows:
        by_px[(r["P"], r["X"])].append(r)

    summary = []
    for p in sorted({r["P"] for r in rows}):
        ext = [extinct_day[(pp, s)] for (pp, s) in extinct_day if pp == p]
        if all(d is not None for d in ext):
            summary.append({
                "P": p,
                "min_X_all_seeds": "non-viable",
                "min_release_patches_all_seeds": "non-viable",
                "X_mean_peak_crosses_threshold": "non-viable",
                "mean_peak_by_X": f"control dies out without releases (females < 1 by day "
                                  f"{min(ext)}-{max(ext)})",
            })
            continue
        xs = sorted(x for (pp, x) in by_px if pp == p)
        mean_peak = [sum(r["peak_suppression"] for r in by_px[(p, x)]) / len(by_px[(p, x)]) for x in xs]
        all_seeds = [x for x in xs if all(r["peak_suppression"] >= threshold for r in by_px[(p, x)])]
        crossing = None
        for (x0, y0), (x1, y1) in zip(zip(xs, mean_peak), zip(xs[1:], mean_peak[1:])):
            if y0 < threshold <= y1:
                crossing = x0 + (threshold - y0) * (x1 - x0) / (y1 - y0)
                break
        if crossing is None and mean_peak and mean_peak[0] >= threshold:
            crossing = xs[0]
        summary.append({
            "P": p,
            "min_X_all_seeds": min(all_seeds) if all_seeds else "",
            "min_release_patches_all_seeds": round(min(all_seeds) * 10201) if all_seeds else "",
            "X_mean_peak_crosses_threshold": round(crossing, 4) if crossing is not None else "",
            "mean_peak_by_X": " ".join(f"{x:g}:{y:.3f}" for x, y in zip(xs, mean_peak)),
        })

    with open(os.path.join(out_dir, "suppression_by_P.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)

    for r in summary:
        print(r)


if __name__ == "__main__":
    main()
