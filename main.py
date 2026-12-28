"""Command-line driver.

    python main.py --random 1000 --seed 1          # random sites in the unit square
    python main.py --input points.txt --emst       # one "x y" pair per line
    python main.py --random 50 --json diagram.json # dump the DCEL
"""

import argparse
import json
import time

from voronoi_dc import build_voronoi, emst_from_dcel
from voronoi_dc import generators as gen


def read_points(path):
    pts = []
    with open(path) as fh:
        for line in fh:
            parts = line.replace(",", " ").split()
            if len(parts) >= 2 and not line.lstrip().startswith("#"):
                pts.append((float(parts[0]), float(parts[1])))
    return pts


def main():
    ap = argparse.ArgumentParser(description="Divide-and-conquer Voronoi diagram")
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--input", help="text file with one 'x y' pair per line")
    src.add_argument("--random", type=int, metavar="N", help="N uniform random sites")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--emst", action="store_true", help="also compute the Euclidean MST")
    ap.add_argument("--validate", action="store_true", help="run the DCEL invariant checks")
    ap.add_argument("--json", metavar="FILE", help="write the DCEL (and EMST) as JSON")
    args = ap.parse_args()

    points = read_points(args.input) if args.input else gen.uniform(args.random, args.seed)
    t0 = time.perf_counter()
    dcel = build_voronoi(points)
    elapsed = time.perf_counter() - t0
    print("input points      : %d (%d distinct sites)" % (len(points), dcel.num_sites))
    print("Voronoi vertices  : %d" % dcel.num_vertices)
    print("Voronoi edges     : %d (= Delaunay edges)" % dcel.num_edges)
    print("construction time : %.4f s" % elapsed)
    if args.validate:
        errors = dcel.validate()
        print("DCEL invariants   : %s" % ("ok" if not errors else errors[:5]))
    out = None
    if args.json:
        out = {"sites": dcel.sites, "vertices": dcel.vertices, "vertex_sites": dcel.vertex_sites,
               "half_edges": {"origin": dcel.he_origin, "twin": dcel.he_twin, "next": dcel.he_next,
                              "prev": dcel.he_prev, "face": dcel.he_face},
               "face_edge": dcel.face_edge, "delaunay_edges": dcel.delaunay_edges()}
    if args.emst:
        t0 = time.perf_counter()
        tree, total = emst_from_dcel(dcel)
        print("EMST              : %d edges, total length %.6f (%.4f s)"
              % (len(tree), total, time.perf_counter() - t0))
        if out is not None:
            out["emst"] = {"edges": tree, "length": total}
    if out is not None:
        with open(args.json, "w") as fh:
            json.dump(out, fh)
        print("wrote", args.json)


if __name__ == "__main__":
    main()
