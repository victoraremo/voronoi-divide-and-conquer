"""Correctness experiments (Tasks 1-3).  Writes results/correctness_log.txt.

    python experiments/run_correctness.py
"""

import os
import random
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from voronoi_dc import build_voronoi, emst_from_dcel, prim_complete_graph
from voronoi_dc import bruteforce as bf
from voronoi_dc import generators as gen

OUT = os.path.join(ROOT, "results")
os.makedirs(OUT, exist_ok=True)
lines = []
failures = 0


def log(text=""):
    print(text)
    lines.append(text)


def verdict(ok):
    global failures
    if not ok:
        failures += 1
    return "PASS" if ok else "FAIL"


def voronoi_case(name, points, unique):
    """D&C diagram vs. the O(n^3) brute-force triangulation + all validators."""
    t0 = time.perf_counter()
    dcel = build_voronoi(points)
    t_dc = time.perf_counter() - t0
    t0 = time.perf_counter()
    brute, degenerate = bf.brute_force_delaunay(dcel.sites)
    t_bf = time.perf_counter() - t0
    ours = set(dcel.delaunay_triangles())
    structure = dcel.validate()
    exact = bf.check_empty_circles_exact(dcel)
    vert_err, worst = bf.check_voronoi_vertices(dcel)
    same = (ours == brute) if unique else (ours <= brute)
    ok = same and not structure and not exact and (not vert_err or not unique)
    log("%-26s n=%4d  V=%4d E=%4d  D&C %.4fs  brute %7.2fs  triangles %s  "
        "DCEL %s  empty-circle %s  max equidist. err %.1e  %s"
        % (name, dcel.num_sites, dcel.num_vertices, dcel.num_edges, t_dc, t_bf,
           "identical" if ours == brute else ("subset" if ours <= brute else "MISMATCH"),
           "ok" if not structure else "BAD", "ok" if not exact else "BAD",
           worst, verdict(ok)))
    return dcel


log("=" * 100)
log("CORRECTNESS LOG - divide-and-conquer Voronoi / Delaunay / EMST")
log("=" * 100)

log("\n[1] Random inputs vs. O(n^3) brute force (triangle sets must be identical)")
for n, trials in ((10, 5), (25, 5), (50, 5), (100, 5), (150, 3), (200, 3)):
    for seed in range(trials):
        voronoi_case("uniform seed=%d" % seed, gen.uniform(n, 1000 * n + seed), True)
for seed in range(3):
    voronoi_case("clustered seed=%d" % seed, gen.gaussian_clusters(200, seed), True)

log("\n[2] Degenerate inputs (triangulation not unique: every D&C triangle must have an")
log("    empty circumcircle under the exact predicate, i.e. be a subset of the brute-force set)")
voronoi_case("grid 10x10", gen.grid(10), False)
voronoi_case("grid 14x14", gen.grid(14), False)
voronoi_case("exactly cocircular", gen.exact_cocircular(), False)
voronoi_case("cocircular + centre", gen.exact_cocircular() + [(0.0, 0.0)], False)
voronoi_case("nearly cocircular (64)", gen.circle(64), False)
voronoi_case("collinear + 1 point", gen.collinear(60) + [(30.0, 5.0)], False)
voronoi_case("random lattice 12x12", gen.integer_lattice_random(200, 12, 3), False)
voronoi_case("duplicated points", gen.with_duplicates(150, 2), False)
for kind in ("horizontal", "vertical", "oblique"):
    d = build_voronoi(gen.collinear(200, kind))
    ok = (not d.validate() and d.num_vertices == 0 and d.num_edges == 199)
    log("%-26s n= 200  V=%4d E=%4d  (parallel bisector lines, no vertices)  %s"
        % ("collinear " + kind, d.num_vertices, d.num_edges, verdict(ok)))

log("\n[3] Voronoi-vertex definition check on larger inputs (O(V n) scan):")
log("    each vertex equidistant from its 3 sites and no other site closer")
for n in (500, 1000, 2000):
    d = build_voronoi(gen.uniform(n, n))
    errs, worst = bf.check_voronoi_vertices(d)
    structure = d.validate()
    log("uniform n=%5d  vertices=%5d  violations=%d  max equidist. err %.1e  DCEL %s  %s"
        % (n, d.num_vertices, len(errs), worst, "ok" if not structure else "BAD",
           verdict(not errs and not structure)))

log("\n[4] Point location by walking the DCEL vs. brute-force nearest site")
rng = random.Random(1)
d = build_voronoi(gen.uniform(2000, 77))
queries = [(rng.uniform(-0.2, 1.2), rng.uniform(-0.2, 1.2)) for _ in range(2000)]
errs = bf.check_cells_by_nearest_site(d, queries)
log("2000 queries on n=2000: %d wrong cells  %s" % (len(errs), verdict(not errs)))

log("\n[5] Closest pair by scanning Voronoi edges vs. O(n^2) brute force (the reduction)")
for n in (100, 500, 2000):
    d = build_voronoi(gen.uniform(n, 5 * n))
    a, b = bf.closest_pair_from_dcel(d), bf.closest_pair_brute(d.sites)
    log("n=%5d  via Voronoi %.6e  brute %.6e  %s" % (n, a[0] ** 0.5, b[0] ** 0.5, verdict(a[0] == b[0])))

log("\n[6] EMST: Kruskal on Delaunay edges vs. Prim on the complete graph (n <= 500)")
for n in (5, 20, 50, 100, 200, 300, 400, 500):
    for seed in range(3):
        d = build_voronoi(gen.uniform(n, 31 * n + seed))
        tree, total = emst_from_dcel(d)
        ref_tree, ref_total = prim_complete_graph(d.sites)
        ok = (len(tree) == n - 1 and abs(total - ref_total) <= 1e-9 * max(1.0, ref_total)
              and set(tree) == set(ref_tree))
        log("uniform n=%3d seed=%d  Delaunay edges=%4d (complete graph: %6d)  "
            "Kruskal %.10f  Prim %.10f  same edges: %s  %s"
            % (n, seed, d.num_edges, n * (n - 1) // 2, total, ref_total,
               set(tree) == set(ref_tree), verdict(ok)))
for name, pts in (("grid 20x20", gen.grid(20)), ("collinear 300", gen.collinear(300)),
                  ("exactly cocircular", gen.exact_cocircular()),
                  ("random lattice", gen.integer_lattice_random(500, 25, 4)),
                  ("clustered 500", gen.gaussian_clusters(500, 9))):
    d = build_voronoi(pts)
    tree, total = emst_from_dcel(d)
    _, ref_total = prim_complete_graph(d.sites)
    ok = len(tree) == d.num_sites - 1 and abs(total - ref_total) <= 1e-9 * max(1.0, ref_total)
    log("%-20s n=%3d  Kruskal %.10f  Prim %.10f  (ties: weights compared)  %s"
        % (name, d.num_sites, total, ref_total, verdict(ok)))

log("\n" + "=" * 100)
log("SUMMARY: %s (%d failing checks)" % ("ALL CHECKS PASSED" if failures == 0 else "FAILURES", failures))
log("=" * 100)
with open(os.path.join(OUT, "correctness_log.txt"), "w") as fh:
    fh.write("\n".join(lines) + "\n")
sys.exit(1 if failures else 0)
