"""Robustness experiment: what happens WITHOUT exact predicates?

Re-runs the constructor on degenerate and near-degenerate inputs with plain
floating-point determinants (``exact=False``) and classifies the outcome.
Each case runs in a child process because a wrong predicate sign can send
the merge into an infinite loop.  Writes results/naive_predicates_log.txt.

    python experiments/run_naive_predicates.py
"""

import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results")
os.makedirs(OUT, exist_ok=True)

CASES = [
    ("uniform random, n=2000", "gen.uniform(2000, 1)"),
    ("grid 30x30", "gen.grid(30)"),
    ("grid 30x30, scaled by 0.1", "[(x * 0.1, y * 0.1) for x, y in gen.grid(30)]"),
    ("grid 30x30, rotated 30 deg", "rot(gen.grid(30), 0.5235987755982988)"),
    ("circle, 300 points", "gen.circle(300)"),
    ("circle, 600 points", "gen.circle(600)"),
    ("circle 600 + centre", "gen.circle(600) + [(0.0, 0.0)]"),
    ("collinear oblique, n=500", "[(0.1 * i, 0.3 * i + 0.7) for i in range(500)]"),
    ("near-collinear (y = x + ulp noise)", "[(0.5 + i * 2.0**-50, 0.5 + ((i * 7919) % 13) * 2.0**-53 + i * 2.0**-50) for i in range(300)]"),
    ("random lattice 40x40 scaled 1/3", "[(x / 3.0, y / 3.0) for x, y in gen.integer_lattice_random(3000, 40, 2)]"),
    ("large offset 1e9 + uniform", "[(1e9 + x, 1e9 + y) for x, y in gen.uniform(2000, 3)]"),
]

CHILD = r"""
import math, sys
sys.path.insert(0, %(root)r)
from voronoi_dc import build_voronoi, generators as gen
from voronoi_dc import bruteforce as bf
def rot(pts, a):
    c, s = math.cos(a), math.sin(a)
    return [(c * x - s * y, s * x + c * y) for x, y in pts]
pts = %(expr)s
try:
    d = build_voronoi(pts, exact=%(exact)s)
except BaseException as exc:
    print("CRASH: " + type(exc).__name__ + ": " + str(exc)[:60]); sys.exit(0)
bad_structure = len(d.validate())
bad_circle = len(bf.check_empty_circles_exact(d)) if d.num_sites <= 3100 else -1
if bad_structure or bad_circle:
    print("WRONG OUTPUT: %%d DCEL invariant violations, %%d non-Delaunay/inverted triangles" %% (bad_structure, bad_circle))
else:
    print("ok")
"""

lines = []


def log(text=""):
    print(text, flush=True)
    lines.append(text)


def run(expr, exact):
    code = CHILD % {"root": ROOT, "expr": expr, "exact": exact}
    try:
        r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=300)
    except subprocess.TimeoutExpired:
        return "NO RESULT after 300 s (killed)"
    out = r.stdout.strip()
    return out if out else "CRASH: " + (r.stderr.strip().splitlines() or ["no output"])[-1][:70]


log("Naive floating-point predicates vs. exact predicates")
log("(output validated with the exact empty-circle test and the DCEL invariants)")
log("-" * 110)
log("%-38s | %-10s | %s" % ("input", "exact", "naive floating point"))
log("-" * 110)
naive_fail = 0
for name, expr in CASES:
    a, b = run(expr, True), run(expr, False)
    naive_fail += b != "ok"
    log("%-38s | %-10s | %s" % (name, a, b))
log("-" * 110)
log("naive predicates failed on %d of %d inputs" % (naive_fail, len(CASES)))
with open(os.path.join(OUT, "naive_predicates_log.txt"), "w") as fh:
    fh.write("\n".join(lines) + "\n")
