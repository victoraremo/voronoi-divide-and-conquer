"""Brute-force baselines used to validate the divide-and-conquer output.

Nothing here shares code paths with the fast algorithm apart from the exact
predicates, so agreement is meaningful evidence of correctness.
"""

from .dcel import INFINITY
from .predicates import make_predicates


def brute_force_delaunay(sites):
    """All Delaunay triangles by definition, in O(n^3) time.

    For every pair (i, j) and each side of the line ij, a linear scan finds
    the site k on that side whose circle through i, j, k contains no other
    site of that side; a second linear scan checks that the circle is empty
    of all sites.  O(n^2) pairs x O(n) work = O(n^3).

    Returns ``(triangles, degenerate)``: a set of sorted site triples whose
    circumcircles contain no site strictly inside, and a flag that is True
    when some fourth site lies exactly on one of those circles (cocircular
    input, for which the Delaunay triangulation is not unique and the
    returned set is the union of all valid triangulations).
    """
    n = len(sites)
    xs = [p[0] for p in sites]
    ys = [p[1] for p in sites]
    orient, incircle, _ = make_predicates(xs, ys)
    triangles = set()
    degenerate = False
    for i in range(n):
        for j in range(i + 1, n):
            best = -1                       # best apex strictly left of i->j
            for k in range(n):
                if k == i or k == j:
                    continue
                if orient(i, j, k) > 0 and (best < 0 or incircle(i, j, best, k) > 0):
                    best = k
            if best < 0:
                continue
            empty = True
            ties = []                       # other sites exactly on the circle
            for k in range(n):
                s = incircle(i, j, best, k)
                if s > 0:
                    empty = False
                    break
                if s == 0 and k != i and k != j and k != best:
                    ties.append(k)
            if empty:
                triangles.add(tuple(sorted((i, j, best))))
                for k in ties:              # same empty circle, same side
                    degenerate = True
                    if orient(i, j, k) > 0:
                        triangles.add(tuple(sorted((i, j, k))))
    return triangles, degenerate


def check_voronoi_vertices(dcel, rel_tol=1e-7):
    """Definition check for every Voronoi vertex, O(V * n) = O(n^2).

    Each vertex must be (numerically) equidistant from its three defining
    sites, and no other site may be closer.  Returns a list of error strings
    and the largest relative deviation observed.
    """
    sites = dcel.sites
    errors = []
    worst = 0.0
    for v, (vx, vy) in enumerate(dcel.vertices):
        i, j, k = dcel.vertex_sites[v]
        d = [((sites[t][0] - vx) ** 2 + (sites[t][1] - vy) ** 2) ** 0.5 for t in (i, j, k)]
        r = max(d)
        scale = max(r, 1e-300)
        dev = (r - min(d)) / scale
        worst = max(worst, dev)
        if dev > rel_tol:
            errors.append("vertex %d is not equidistant from its sites" % v)
        limit = r * (1.0 - rel_tol)
        for t, (sx, sy) in enumerate(sites):
            if ((sx - vx) ** 2 + (sy - vy) ** 2) ** 0.5 < limit and t not in (i, j, k):
                errors.append("site %d is inside the circle of vertex %d" % (t, v))
                break
    return errors, worst


def check_empty_circles_exact(dcel):
    """Exact Delaunay test: no site strictly inside any triangle's circle.

    Unlike :func:`check_voronoi_vertices` this uses the exact in-circle
    predicate on the sites themselves, so it is immune to rounding in the
    circumcenter coordinates and stays valid for degenerate input.
    """
    sites = dcel.sites
    xs = [p[0] for p in sites]
    ys = [p[1] for p in sites]
    orient, incircle, _ = make_predicates(xs, ys)
    errors = []
    for v, (i, j, k) in enumerate(dcel.vertex_sites):
        if orient(i, j, k) <= 0:
            errors.append("triangle %d is not counter-clockwise" % v)
            continue
        for t in range(len(sites)):
            if incircle(i, j, k, t) > 0:
                errors.append("site %d violates triangle %d" % (t, v))
                break
    return errors


def check_cells_by_nearest_site(dcel, queries):
    """Point location by walking the DCEL must find the true nearest site.

    Starting from site 0, repeatedly step to a neighbouring cell whose site
    is closer to the query.  The walk stops in a cell whose site is closer
    than all of its neighbours; if the cell boundaries are correct that cell
    contains the query, so its site must be a globally nearest site (found
    here by an O(n) scan).
    """
    sites = dcel.sites
    errors = []
    for qx, qy in queries:
        dist = [(sx - qx) ** 2 + (sy - qy) ** 2 for sx, sy in sites]
        cur = 0
        while True:
            step = min(dcel.neighbors(cur), key=dist.__getitem__, default=cur)
            if dist[step] < dist[cur]:
                cur = step
            else:
                break
        if dist[cur] > min(dist):
            errors.append("walk for query (%g, %g) stopped in the wrong cell" % (qx, qy))
    return errors


def closest_pair_brute(sites):
    """O(n^2) closest pair (squared distance, i, j)."""
    best = (float("inf"), -1, -1)
    for i in range(len(sites)):
        xi, yi = sites[i]
        for j in range(i + 1, len(sites)):
            d = (sites[j][0] - xi) ** 2 + (sites[j][1] - yi) ** 2
            if d < best[0]:
                best = (d, i, j)
    return best


def closest_pair_from_dcel(dcel):
    """Closest pair by scanning the O(n) Voronoi edges (the reduction used in
    the lower-bound argument)."""
    sites = dcel.sites
    best = (float("inf"), -1, -1)
    for a, b in dcel.delaunay_edges():
        d = (sites[a][0] - sites[b][0]) ** 2 + (sites[a][1] - sites[b][1]) ** 2
        if d < best[0]:
            best = (d, a, b)
    return best


def count_unbounded(dcel):
    return sum(1 for h in range(len(dcel.he_origin)) if dcel.he_origin[h] == INFINITY)
