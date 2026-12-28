"""Timing / memory experiments (Task 2).  Writes results/timing.csv and
results/timing_summary.json.

    python experiments/run_timing.py            # full run (n up to 10^5)
    python experiments/run_timing.py --quick    # n up to 10^4
"""

import csv
import gc
import json
import math
import os
import platform
import sys
import time
import tracemalloc

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from voronoi_dc import emst_from_dcel
from voronoi_dc import generators as gen
from voronoi_dc.dcel import build_dcel
from voronoi_dc.delaunay import triangulate
from voronoi_dc.voronoi import prepare_sites

OUT = os.path.join(ROOT, "results")
os.makedirs(OUT, exist_ok=True)
QUICK = "--quick" in sys.argv
SIZES = [100, 300, 1000, 3000, 10000] + ([] if QUICK else [30000, 100000])
TRIALS = 5
REPS = 3


def timed_build(points):
    """Best of REPS repetitions (the minimum is the standard estimator for
    wall-clock benchmarks: OS scheduling and CPU frequency scaling only ever
    add time)."""
    return min((timed_build_once(points) for _ in range(REPS)), key=lambda r: r["total"])


def timed_build_once(points):
    """Construction time split by phase (no I/O, no generation)."""
    gc.collect()
    t0 = time.perf_counter()
    sites, _ = prepare_sites(points)
    xs = [p[0] for p in sites]
    ys = [p[1] for p in sites]
    t1 = time.perf_counter()
    mesh = triangulate(xs, ys)
    t2 = time.perf_counter()
    dcel = build_dcel(mesh, sites)
    t3 = time.perf_counter()
    emst_from_dcel(dcel)
    t4 = time.perf_counter()
    return {"sort": t1 - t0, "dc": t2 - t1, "dcel": t3 - t2, "total": t3 - t0,
            "emst": t4 - t3, "cross": mesh.merge_stats[0], "deleted": mesh.merge_stats[1],
            "exact_orient": mesh.exact_calls[0], "exact_incircle": mesh.exact_calls[1],
            "edges": dcel.num_edges, "vertices": dcel.num_vertices}


def fit(xs, ys):
    """Least-squares fit y = c*x through the origin; returns (c, R^2)."""
    c = sum(x * y for x, y in zip(xs, ys)) / sum(x * x for x in xs)
    mean = sum(ys) / len(ys)
    ss_res = sum((y - c * x) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - mean) ** 2 for y in ys)
    return c, 1.0 - ss_res / ss_tot


rows = []
print("%8s %6s %10s %10s %10s %10s %10s" % ("n", "trial", "sort", "D&C", "DCEL", "total", "EMST"))
for n in SIZES:
    for trial in range(TRIALS):
        r = timed_build(gen.uniform(n, seed=7919 * n + trial))
        r.update(n=n, trial=trial)
        rows.append(r)
        print("%8d %6d %10.5f %10.5f %10.5f %10.5f %10.5f"
              % (n, trial, r["sort"], r["dc"], r["dcel"], r["total"], r["emst"]))

fields = ["n", "trial", "sort", "dc", "dcel", "total", "emst", "cross", "deleted",
          "exact_orient", "exact_incircle", "edges", "vertices"]
with open(os.path.join(OUT, "timing.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields)
    w.writeheader()
    w.writerows(rows)

# ---- model fits on all individual trials ---------------------------------
ns = [r["n"] for r in rows]
ts = [r["total"] for r in rows]
models = {
    "n": [float(n) for n in ns],
    "n log2 n": [n * math.log2(n) for n in ns],
    "n^2": [float(n) ** 2 for n in ns],
}
fits = {name: fit(x, ts) for name, x in models.items()}
# Fits to the four required sizes only (10^2 .. 10^5), as the brief specifies.
req = [r for r in rows if r["n"] in (100, 1000, 10000, 100000)]
req_fit = fit([r["n"] * math.log2(r["n"]) for r in req], [r["total"] for r in req])
# Log-log slope (empirical exponent) of the mean times.
means = {}
for n in SIZES:
    sel = [r for r in rows if r["n"] == n]
    means[n] = {k: sum(r[k] for r in sel) / len(sel) for k in fields if k not in ("n", "trial")}
    means[n]["std_total"] = (sum((r["total"] - means[n]["total"]) ** 2 for r in sel) / len(sel)) ** 0.5
lx = [math.log(n) for n in SIZES]
ly = [math.log(means[n]["total"]) for n in SIZES]
mx, my = sum(lx) / len(lx), sum(ly) / len(ly)
slope = sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx)

print("\nmean total time, normalised:")
print("%8s %12s %16s %14s %22s" % ("n", "mean t (s)", "t/(n log2 n) us", "t/n us", "merge ops/(n log2 n)"))
for n in SIZES:
    m = means[n]
    print("%8d %12.5f %16.4f %14.3f %22.4f"
          % (n, m["total"], 1e6 * m["total"] / (n * math.log2(n)), 1e6 * m["total"] / n,
             (m["cross"] + m["deleted"]) / (n * math.log2(n))))
print("\nleast-squares fits t = c * f(n) over all %d runs:" % len(rows))
for name, (c, r2) in fits.items():
    print("  f(n) = %-9s c = %.4e   R^2 = %.6f" % (name, c, r2))
print("  required sizes only (10^2..10^5), f = n log2 n: c = %.4e  R^2 = %.6f" % req_fit)
print("  log-log slope of mean time vs n: %.4f" % slope)

# ---- memory ----------------------------------------------------------------
memory = {}
for n in ([1000, 10000] if QUICK else [1000, 10000, 100000]):
    pts = gen.uniform(n, seed=n)
    gc.collect()
    tracemalloc.start()
    sites, _ = prepare_sites(pts)
    mesh = triangulate([p[0] for p in sites], [p[1] for p in sites])
    after_mesh, _ = tracemalloc.get_traced_memory()
    dcel = build_dcel(mesh, sites)
    current, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    memory[n] = {"mesh_bytes": after_mesh, "peak_bytes": peak, "bytes_per_site": peak / n,
                 "quad_edge_records": len(mesh.onext) // 4, "live_edges": dcel.num_edges}
    print("memory n=%7d: quad-edge mesh %.1f MB, peak %.1f MB (%.0f bytes/site); "
          "%d quad-edge records allocated for %d live edges"
          % (n, after_mesh / 2 ** 20, peak / 2 ** 20, peak / n,
             memory[n]["quad_edge_records"], dcel.num_edges))
    del mesh, dcel, sites, pts

summary = {
    "python": platform.python_version(), "machine": platform.processor() or platform.machine(),
    "system": platform.platform(), "sizes": SIZES, "trials": TRIALS, "reps": REPS,
    "means": {str(n): means[n] for n in SIZES},
    "fits": {name: {"c": c, "r2": r2} for name, (c, r2) in fits.items()},
    "fit_required_sizes": {"c": req_fit[0], "r2": req_fit[1]},
    "loglog_slope": slope, "memory": {str(k): v for k, v in memory.items()},
}
with open(os.path.join(OUT, "timing_summary.json"), "w") as fh:
    json.dump(summary, fh, indent=2)
print("\nwrote results/timing.csv and results/timing_summary.json")
