"""Divide-and-conquer construction (Shamos-Hoey / Guibas-Stolfi).

The algorithm is run on the quad-edge structure of Guibas and Stolfi, which
stores a planar subdivision and its dual *simultaneously*: every quad-edge
record holds a Delaunay edge and the Voronoi edge that crosses it.  Building
the Delaunay triangulation by divide and conquer therefore builds the Voronoi
diagram by divide and conquer, and each step has a direct Voronoi reading:

* the "cross" edges created by the merge (one endpoint in L, one in R) are
  exactly the duals of the edges of the **separating chain** between
  Vor(L) and Vor(R);
* the edges deleted by the merge are the duals of the pieces of Vor(L) and
  Vor(R) that lie on the wrong side of that chain and are clipped away;
* the bottom-to-top "rising bubble" walk is the zipper that traces the
  chain from its lower unbounded ray to its upper unbounded ray.

Storage layout
--------------
Edge records live in flat Python lists.  Quad-edge ``q`` owns the four
directed edges ``4q .. 4q+3``:

    e          a primal (Delaunay) edge, origin -> destination
    rot(e)     its dual (Voronoi) edge, right face -> left face
    sym(e)     the reversed primal edge   (= e ^ 2)
    invrot(e)  the reversed dual edge

``onext[e]`` is the next edge counter-clockwise around the origin of ``e``;
``org[e]`` is the origin site for primal edges (``-1`` for dual edges, and
``DEAD`` for deleted records).
"""

from .predicates import make_predicates

DEAD = -2


class Triangulation:
    """Result of the divide-and-conquer phase (a quad-edge mesh)."""

    __slots__ = ("xs", "ys", "onext", "org", "hull_edge", "chain",
                 "exact_calls", "merge_stats")

    def __init__(self, xs, ys):
        self.xs = xs
        self.ys = ys
        self.onext = []
        self.org = []
        self.hull_edge = -1      # ccw hull edge leaving the leftmost site
        self.chain = []          # cross edges of the top-level merge
        self.exact_calls = (0, 0)
        self.merge_stats = None  # (cross edges created, edges deleted)

    def num_sites(self):
        return len(self.xs)

    def alive_edges(self):
        """All live directed primal edges."""
        org = self.org
        return [e for e in range(0, len(org), 2) if org[e] >= 0]


def triangulate(xs, ys, exact=True):
    """Delaunay triangulation of sites sorted lexicographically by (x, y).

    The sites must be distinct.  Runs in O(n log n): T(n) = 2T(n/2) + O(n).
    ``exact=False`` switches to unfiltered floating-point predicates (unsafe;
    used only to demonstrate why exact predicates are needed).
    """
    mesh = Triangulation(xs, ys)
    n = len(xs)
    onext = mesh.onext
    org = mesh.org
    orient, incircle, stats = make_predicates(xs, ys, exact)
    counters = [0, 0]  # cross edges created, edges deleted (over all merges)

    # ---- quad-edge primitives -------------------------------------------
    free = []          # records of deleted edges, recycled by make_edge

    def make_edge(a, b):
        if free:
            e = free.pop()
            onext[e] = e
            onext[e + 1] = e + 3
            onext[e + 2] = e + 2
            onext[e + 3] = e + 1
            org[e] = a
            org[e + 2] = b
            return e
        e = len(onext)
        onext.extend((e, e + 3, e + 2, e + 1))
        org.extend((a, -1, b, -1))
        return e

    def splice(a, b):
        alpha = onext[a]
        alpha = (alpha & -4) | ((alpha + 1) & 3)      # rot(onext[a])
        beta = onext[b]
        beta = (beta & -4) | ((beta + 1) & 3)         # rot(onext[b])
        onext[a], onext[b] = onext[b], onext[a]
        onext[alpha], onext[beta] = onext[beta], onext[alpha]

    def oprev(e):
        r = onext[(e & -4) | ((e + 1) & 3)]
        return (r & -4) | ((r + 1) & 3)

    def lnext(e):
        r = onext[(e & -4) | ((e + 3) & 3)]
        return (r & -4) | ((r + 1) & 3)

    def connect(a, b):
        """Add an edge from dest(a) to org(b) sharing their left face."""
        e = make_edge(org[a ^ 2], org[b])
        splice(e, lnext(a))
        splice(e ^ 2, b)
        return e

    def delete(e):
        splice(e, oprev(e))
        splice(e ^ 2, oprev(e ^ 2))
        org[e] = org[e ^ 2] = DEAD
        free.append(e & -4)

    # ---- recursion --------------------------------------------------------
    def build(lo, hi):
        """Triangulate sites lo..hi-1; return (ldo, rdo) hull handles."""
        size = hi - lo
        if size == 2:
            a = make_edge(lo, lo + 1)
            return a, a ^ 2
        if size == 3:
            a = make_edge(lo, lo + 1)
            b = make_edge(lo + 1, lo + 2)
            splice(a ^ 2, b)
            turn = orient(lo, lo + 1, lo + 2)
            if turn > 0:
                connect(b, a)
                return a, b ^ 2
            if turn < 0:
                c = connect(b, a)
                return c ^ 2, c
            return a, b ^ 2            # three collinear sites: a path

        mid = (lo + hi) // 2
        ldo, ldi = build(lo, mid)
        rdi, rdo = build(mid, hi)
        return merge(ldo, ldi, rdi, rdo)

    def merge(ldo, ldi, rdi, rdo):
        # 1. Lower common tangent of the two hulls: the dual of the bottom
        #    unbounded ray of the separating chain.
        while True:
            if orient(org[rdi], org[ldi], org[ldi ^ 2]) > 0:      # left of ldi
                ldi = lnext(ldi)
            elif orient(org[ldi], org[rdi ^ 2], org[rdi]) > 0:    # right of rdi
                rdi = onext[rdi ^ 2]                              # rprev
            else:
                break
        basel = connect(rdi ^ 2, ldi)
        if org[ldi] == org[ldo]:
            ldo = basel ^ 2
        if org[rdi] == org[rdo]:
            rdo = basel
        chain = [basel]
        created = 1
        deleted = 0

        # 2. Zipper: climb from the lower tangent to the upper tangent.
        while True:
            bo = org[basel]          # site in R
            bd = org[basel ^ 2]      # site in L

            # Left candidate: clip L edges that fail the in-circle test.
            lcand = onext[basel ^ 2]
            lvalid = orient(org[lcand ^ 2], bd, bo) > 0
            if lvalid:
                nxt = onext[lcand]
                while incircle(bd, bo, org[lcand ^ 2], org[nxt ^ 2]) > 0:
                    delete(lcand)
                    deleted += 1
                    lcand = nxt
                    nxt = onext[lcand]

            # Right candidate: symmetric.
            rcand = oprev(basel)
            rvalid = orient(org[rcand ^ 2], bd, bo) > 0
            if rvalid:
                nxt = oprev(rcand)
                while incircle(bd, bo, org[rcand ^ 2], org[nxt ^ 2]) > 0:
                    delete(rcand)
                    deleted += 1
                    rcand = nxt
                    nxt = oprev(rcand)

            if not lvalid and not rvalid:
                break                 # basel is the upper common tangent

            # Choose the candidate whose circle is empty: this is the next
            # Voronoi vertex met by the separating chain.
            if (not lvalid) or (rvalid and incircle(
                    org[lcand ^ 2], org[lcand], org[rcand], org[rcand ^ 2]) > 0):
                basel = connect(rcand, basel ^ 2)
            else:
                basel = connect(basel ^ 2, lcand ^ 2)
            chain.append(basel)
            created += 1

        counters[0] += created
        counters[1] += deleted
        mesh.chain = chain            # the last merge executed is the top one
        return ldo, rdo

    if n >= 2:
        ldo, _ = build(0, n)
        mesh.hull_edge = ldo
    mesh.exact_calls = (stats[0], stats[1])
    mesh.merge_stats = (counters[0], counters[1])
    return mesh
