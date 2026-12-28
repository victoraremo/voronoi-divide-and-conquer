"""Unit tests.  Run from the project root with:  python -m unittest -v"""

import os
import random
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from voronoi_dc import INFINITY, build_voronoi, emst_from_dcel, prim_complete_graph
from voronoi_dc import bruteforce as bf
from voronoi_dc import generators as gen
from voronoi_dc.emst import UnionFind
from voronoi_dc.predicates import make_predicates


def full_check(test, points, expect_unique=None):
    """Build the diagram and run every validator on it."""
    dcel = build_voronoi(points)
    test.assertEqual(dcel.validate(), [])
    test.assertEqual(bf.check_empty_circles_exact(dcel), [])
    brute, degenerate = bf.brute_force_delaunay(dcel.sites)
    ours = set(dcel.delaunay_triangles())
    test.assertEqual(len(ours), dcel.num_vertices)
    test.assertTrue(ours <= brute, "found a non-Delaunay triangle")
    if expect_unique is None:
        expect_unique = not degenerate
    if expect_unique:
        test.assertEqual(ours, brute)
    return dcel


class PredicateTests(unittest.TestCase):
    def test_orientation_signs(self):
        xs, ys = [0.0, 1.0, 0.0, 2.0], [0.0, 0.0, 1.0, 0.0]
        orient, _, _ = make_predicates(xs, ys)
        self.assertGreater(orient(0, 1, 2), 0)
        self.assertLess(orient(0, 2, 1), 0)
        self.assertEqual(orient(0, 1, 3), 0)

    def test_incircle_signs(self):
        xs, ys = [1.0, 0.0, -1.0, 0.0, 0.0, 5.0], [0.0, 1.0, 0.0, -1.0, 0.0, 5.0]
        _, incircle, _ = make_predicates(xs, ys)
        self.assertGreater(incircle(0, 1, 2, 4), 0)
        self.assertLess(incircle(0, 1, 2, 5), 0)
        self.assertEqual(incircle(0, 1, 2, 3), 0)

    def test_exact_fallback_on_nearly_collinear_points(self):
        # Classic failure case for naive floating point (Kettner et al.).
        base = 0.5
        ulp = 2.0 ** -53
        xs = [base + i * ulp for i in range(8)] + [12.0, 24.0]
        ys = [base + i * ulp for i in range(8)] + [12.0, 24.0]
        orient, _, stats = make_predicates(xs, ys)
        for i in range(8):
            self.assertEqual(orient(i, 8, 9), 0)      # all on the line y = x
        self.assertGreater(stats[0], 0)


class SmallInputTests(unittest.TestCase):
    def test_empty_and_single(self):
        self.assertEqual(build_voronoi([]).num_edges, 0)
        d = build_voronoi([(1.0, 2.0)])
        self.assertEqual((d.num_sites, d.num_edges, d.num_vertices), (1, 0, 0))

    def test_two_points(self):
        d = build_voronoi([(0.0, 0.0), (2.0, 0.0)])
        self.assertEqual((d.num_edges, d.num_vertices), (1, 0))
        self.assertEqual(d.validate(), [])
        (a, b), = d.segments(10.0)
        self.assertAlmostEqual(a[0], 1.0)
        self.assertAlmostEqual(b[0], 1.0)

    def test_triangle(self):
        d = full_check(self, [(0.0, 0.0), (4.0, 0.0), (0.0, 4.0)])
        self.assertEqual((d.num_edges, d.num_vertices), (3, 1))
        self.assertAlmostEqual(d.vertices[0][0], 2.0)
        self.assertAlmostEqual(d.vertices[0][1], 2.0)
        self.assertFalse(any(d.is_bounded(f) for f in range(3)))

    def test_bounded_cell_and_rays(self):
        pts = [(0.0, 0.0), (4.0, 0.0), (0.0, 4.0), (4.0, 4.1), (2.0, 2.05)]
        d = full_check(self, pts)
        centre = d.sites.index((2.0, 2.05))
        self.assertTrue(d.is_bounded(centre))
        self.assertEqual(sorted(d.neighbors(centre)), [f for f in range(5) if f != centre])
        # every ray must point away from the sites: its far end is closer to
        # its own two sites than to any other.
        for h in range(len(d.he_twin)):
            if d.he_origin[h] == INFINITY or d.destination(h) == INFINITY:
                a, b = d.edge_segment(h, 100.0)
                far = a if d.he_origin[h] == INFINITY else b
                dist = sorted(((far[0] - x) ** 2 + (far[1] - y) ** 2, i)
                              for i, (x, y) in enumerate(d.sites))
                own = {d.he_face[h], d.he_face[d.he_twin[h]]}
                self.assertEqual({dist[0][1], dist[1][1]}, own)


class RandomInputTests(unittest.TestCase):
    def test_uniform_against_brute_force(self):
        for n in (4, 5, 6, 7, 8, 9, 10, 17, 33, 64, 100):
            for seed in range(3):
                full_check(self, gen.uniform(n, seed), expect_unique=True)

    def test_clustered_against_brute_force(self):
        for seed in range(3):
            full_check(self, gen.gaussian_clusters(80, seed), expect_unique=True)

    def test_voronoi_vertex_definition(self):
        d = build_voronoi(gen.uniform(300, 7))
        errors, worst = bf.check_voronoi_vertices(d)
        self.assertEqual(errors, [])
        self.assertLess(worst, 1e-7)

    def test_euler_counts(self):
        d = build_voronoi(gen.uniform(500, 3))
        hull = bf.count_unbounded(d)           # one incoming ray per hull edge
        n = d.num_sites
        self.assertEqual(d.num_vertices, 2 * n - 2 - hull)
        self.assertEqual(d.num_edges, 3 * n - 3 - hull)

    def test_point_location_walk(self):
        d = build_voronoi(gen.uniform(400, 11))
        rng = random.Random(5)
        queries = [(rng.uniform(-0.5, 1.5), rng.uniform(-0.5, 1.5)) for _ in range(300)]
        self.assertEqual(bf.check_cells_by_nearest_site(d, queries), [])

    def test_closest_pair_reduction(self):
        for seed in range(5):
            d = build_voronoi(gen.uniform(200, seed))
            self.assertEqual(bf.closest_pair_from_dcel(d)[0], bf.closest_pair_brute(d.sites)[0])

    def test_input_order_is_irrelevant(self):
        pts = gen.uniform(60, 2)
        a = set(build_voronoi(pts).delaunay_triangles())
        random.Random(1).shuffle(pts)
        self.assertEqual(a, set(build_voronoi(pts).delaunay_triangles()))


class DegenerateInputTests(unittest.TestCase):
    def test_collinear_points(self):
        for kind in ("horizontal", "vertical", "oblique"):
            for n in (2, 3, 4, 5, 9, 16, 33):
                d = build_voronoi(gen.collinear(n, kind))
                self.assertEqual(d.validate(), [])
                self.assertEqual(d.num_vertices, 0)      # parallel lines only
                self.assertEqual(d.num_edges, n - 1)
                self.assertEqual(sorted(d.delaunay_edges()), [(i, i + 1) for i in range(n - 1)])

    def test_collinear_plus_one(self):
        for n in (3, 6, 15):
            d = full_check(self, gen.collinear(n) + [(n / 2.0, 3.0)])
            self.assertEqual(d.num_vertices, n - 1)

    def test_square_grid(self):
        for side in (2, 3, 4, 7, 10):
            d = full_check(self, gen.grid(side))
            self.assertEqual(d.num_vertices, 2 * (side - 1) ** 2)

    def test_exactly_cocircular(self):
        pts = gen.exact_cocircular()
        self.assertGreaterEqual(len(pts), 20)
        d = full_check(self, pts)
        self.assertEqual(d.num_vertices, len(pts) - 2)
        for vx, vy in d.vertices:                 # all vertices coincide at 0
            self.assertAlmostEqual(vx, 0.0, places=6)
            self.assertAlmostEqual(vy, 0.0, places=6)
        full_check(self, pts + [(0.0, 0.0)])

    def test_nearly_cocircular(self):
        for n in (8, 31, 64):
            full_check(self, gen.circle(n))

    def test_duplicates_are_merged(self):
        pts = gen.with_duplicates(60, 4)
        d = full_check(self, pts)
        self.assertEqual(d.num_sites, 60)
        self.assertEqual(len(set(d.input_index)), 60)
        self.assertEqual(build_voronoi([(1.0, 1.0)] * 5).num_sites, 1)

    def test_random_lattice_points(self):
        for seed in range(8):
            full_check(self, gen.integer_lattice_random(70, 9, seed))

    def test_huge_and_tiny_coordinates(self):
        rng = random.Random(9)
        full_check(self, [(1e12 + rng.random(), -1e12 + rng.random()) for _ in range(50)])
        full_check(self, [(rng.random() * 1e-150, rng.random() * 1e-150) for _ in range(50)])


class EMSTTests(unittest.TestCase):
    def test_union_find(self):
        uf = UnionFind(5)
        self.assertTrue(uf.union(0, 1))
        self.assertTrue(uf.union(3, 4))
        self.assertFalse(uf.union(1, 0))
        self.assertEqual(uf.components, 3)
        self.assertTrue(uf.union(1, 4))
        self.assertEqual(uf.find(0), uf.find(3))

    def test_matches_prim_on_random_points(self):
        for n in (2, 3, 10, 50, 200, 500):
            for seed in range(3):
                d = build_voronoi(gen.uniform(n, seed))
                tree, total = emst_from_dcel(d)
                ref_tree, ref_total = prim_complete_graph(d.sites)
                self.assertEqual(len(tree), n - 1)
                self.assertAlmostEqual(total, ref_total, delta=1e-9 * max(1.0, ref_total))
                self.assertEqual(set(tree), set(ref_tree))     # unique for distinct weights

    def test_matches_prim_on_degenerate_points(self):
        cases = [gen.grid(12), gen.collinear(40), gen.exact_cocircular(),
                 gen.integer_lattice_random(200, 15, 1), gen.circle(50)]
        for pts in cases:
            d = build_voronoi(pts)
            tree, total = emst_from_dcel(d)
            _, ref_total = prim_complete_graph(d.sites)
            self.assertEqual(len(tree), d.num_sites - 1)
            self.assertAlmostEqual(total, ref_total, delta=1e-9 * max(1.0, ref_total))


if __name__ == "__main__":
    unittest.main(verbosity=2)
