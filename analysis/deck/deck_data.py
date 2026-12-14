"""Extracts the numbers for slides 2-5 into deck_data.json.

python3 deck_data.py SWEEP_DIR LONG_DIR OUT.json
SWEEP_DIR: the 300-day sweep (500 males, releases from day 100), all P and X.
LONG_DIR:  600-day reruns of controls, the per-seed X needed, and panel runs.
"""
import json
import math
import os
import re
import sys

sweep, long_dir, out = sys.argv[1:4]
PAT = re.compile(r"P([\d.]+)_X([\d.]+)_s(\d+)$")
THRESH = 0.9


def females(path):
    days, f = [], []
    with open(path) as fh:
        next(fh)
        for line in fh:
            d, a, b, *_ = line.split()
            days.append(int(d))
            f.append(float(a) + float(b))
    return days, f


def load(folder):
    runs = {}
    for name in os.listdir(folder):
        m = PAT.match(name)
        p = os.path.join(folder, name, "summary.txt")
        if m and os.path.exists(p):
            runs[(float(m[1]), float(m[2]), int(m[3]))] = females(p)
    return runs


def suppression(runs, key):
    p, x, s = key
    days, f = runs[key]
    _, c = runs[(p, 0.0, s)]
    return days, [1 - a / b if b > 0 else 0.0 for a, b in zip(f, c)]


S = load(sweep)
L = load(long_dir)
Ps = sorted({k[0] for k in S})
seeds = sorted({k[2] for k in S})

# Slide 3: X at which each seed's peak suppression reaches 0.9 (linear interpolation on the grid).
x_needed = []
for p in Ps:
    for s in seeds:
        xs = sorted(k[1] for k in S if k[0] == p and k[2] == s and k[1] > 0)
        peaks = [max(suppression(S, (p, x, s))[1]) for x in xs]
        est = None
        for (x0, y0), (x1, y1) in zip(zip(xs, peaks), zip(xs[1:], peaks[1:])):
            if y0 < THRESH <= y1:
                est = x0 + (THRESH - y0) * (x1 - x0) / (y1 - y0)
                break
        if est is None and peaks[0] >= THRESH:
            est = xs[0]
        smallest = next((x for x, y in zip(xs, peaks) if y >= THRESH), None)
        x_needed.append({"P": p, "seed": s, "X": est, "X_grid": smallest})

# Power-law trend X = a P^b, fitted on log-log to all seeds, leaving out the lowest P (whose
# no-release population declines on its own).
fit = [r for r in x_needed if r["X"] and r["P"] > min(Ps)]
lx = [math.log(r["P"]) for r in fit]
ly = [math.log(r["X"]) for r in fit]
n = len(lx)
mx, my = sum(lx) / n, sum(ly) / n
b = sum((u - mx) * (v - my) for u, v in zip(lx, ly)) / sum((u - mx) ** 2 for u in lx)
a = math.exp(my - b * mx)
ss_res = sum((v - (math.log(a) + b * u)) ** 2 for u, v in zip(lx, ly))
ss_tot = sum((v - my) ** 2 for v in ly)
x_trend = {"a": a, "b": b, "r2_log": 1 - ss_res / ss_tot}

# Quadratic trend X = c0 + c1 P + c2 P^2 (least squares, same points).
import numpy as np
P_ = np.array([r["P"] for r in fit])
X_ = np.array([r["X"] for r in fit])
c2, c1, c0 = np.polyfit(P_, X_, 2)
pred = c0 + c1 * P_ + c2 * P_ ** 2
x_trend.update({"quad": [c0, c1, c2],
                "r2_quad": float(1 - ((X_ - pred) ** 2).sum() / ((X_ - X_.mean()) ** 2).sum())})

# Slide 4: days at >= 90% suppression in the 600-day reruns, at each seed's smallest grid X.
durations = []
for r in x_needed:
    key = (r["P"], r["X_grid"], r["seed"])
    if r["X_grid"] is None or key not in L:
        continue
    days, sup = suppression(L, key)
    above = [d for d, v in zip(days, sup) if v >= THRESH]
    _, ctrl = L[(r["P"], 0.0, r["seed"])]
    _, rel = L[key]
    durations.append({
        "P": r["P"], "seed": r["seed"], "X": r["X_grid"], "days": len(above),
        "first": above[0] if above else None, "last": above[-1] if above else None,
        "still_at_end": bool(above) and above[-1] == days[-1],
        "release_extinct": rel[-1] < 1, "control_end": ctrl[-1], "control_day100": ctrl[99],
    })

# Slide 5: trajectories for the panel runs (seed 1), every 2nd day.
panels = {}
for (p, x, s) in sorted(L):
    if s != 1:
        continue
    days, f = L[(p, x, s)]
    panels.setdefault(str(p), {})[str(x)] = {"days": days[1::2], "females": f[1::2]}

json.dump({"x_needed": x_needed, "x_trend": x_trend, "durations": durations, "panels": panels},
          open(out, "w"), indent=1)
for r in x_needed:
    print("X", r)
print("trend", x_trend)
for r in durations:
    print("D", r)
