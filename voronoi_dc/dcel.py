"""Doubly-connected edge list (DCEL) for the Voronoi diagram.

Records (all stored in parallel lists, indexed by integer ids):

Face ``f``  (one per site; face ``f`` is the Voronoi cell of ``sites[f]``)
    face_edge[f]      one half-edge on the boundary of the cell (-1 if none)

Vertex ``v`` (one per Delaunay triangle; its circumcenter)
    vertices[v]       (x, y)
    vertex_sites[v]   the three sites equidistant from the vertex (ccw)
    vertex_edge[v]    one half-edge leaving the vertex
    The id ``INFINITY`` (-1) denotes the vertex at infinity, which closes
    the unbounded cells so that *every* cell boundary is a cycle.

Half-edge ``h`` (two per Voronoi edge, each has its cell on the LEFT)
    he_origin[h]      start vertex (INFINITY for an incoming ray)
    he_twin[h]        the oppositely directed half-edge in the adjacent cell
    he_next[h]        next half-edge counter-clockwise around the cell
    he_prev[h]        previous half-edge around the cell
    he_face[h]        the site whose cell lies to the left

The Delaunay triangulation is the dual: half-edge ``h`` separates the cells
of sites ``he_face[h]`` and ``he_face[he_twin[h]]``, so each twin pair is one
Delaunay edge.
"""

from .predicates import circumcenter

INFINITY = -1
_UNSET = -2


class VoronoiDCEL:
    __slots__ = ("sites", "vertices", "vertex_sites", "vertex_edge",
                 "he_origin", "he_twin", "he_next", "he_prev", "he_face",
                 "face_edge", "chain", "input_index")

    def __init__(self, sites):
        self.sites = sites
        self.vertices = []
        self.vertex_sites = []
        self.vertex_edge = []
        self.he_origin = []
        self.he_twin = []
        self.he_next = []
        self.he_prev = []
        self.he_face = []
        self.face_edge = [-1] * len(sites)
        self.chain = []          # half-edges of the top-level separating chain
        self.input_index = []    # sites[i] came from points[input_index[i]]

    # ---- basic queries ----------------------------------------------------
    @property
    def num_sites(self):
        return len(self.sites)

    @property
    def num_vertices(self):
        return len(self.vertices)

    @property
    def num_edges(self):
        return len(self.he_twin) // 2

    def destination(self, h):
        return self.he_origin[self.he_twin[h]]

    def cell(self, f):
        """Half-edges bounding the cell of site ``f`` in ccw order."""
        start = self.face_edge[f]
        out = []
        if start < 0:
            return out
        h = start
        nxt = self.he_next
        while True:
            out.append(h)
            h = nxt[h]
            if h == start:
                return out

    def is_bounded(self, f):
        origin = self.he_origin
        return all(origin[h] != INFINITY for h in self.cell(f))

    def neighbors(self, f):
        """Sites whose cells share an edge with the cell of ``f``."""
        return [self.he_face[self.he_twin[h]] for h in self.cell(f)]

    def delaunay_edges(self):
        """Dual edges: one (i, j) pair per Voronoi edge, with i < j."""
        face, twin = self.he_face, self.he_twin
        out = []
        for h in range(len(twin)):
            t = twin[h]
            if h < t:
                a, b = face[h], face[t]
                out.append((a, b) if a < b else (b, a))
        return out

    def delaunay_triangles(self):
        """Sorted site triples, one per Voronoi vertex."""
        return [tuple(sorted(t)) for t in self.vertex_sites]

    # ---- geometry ---------------------------------------------------------
    def edge_segment(self, h, far):
        """Endpoints of the Voronoi edge of ``h``; rays/lines are cut at
        distance ``far`` from their anchor point."""
        t = self.he_twin[h]
        o, d = self.he_origin[h], self.he_origin[t]
        if o != INFINITY and d != INFINITY:
            return self.vertices[o], self.vertices[d]
        px, py = self.sites[self.he_face[h]]
        qx, qy = self.sites[self.he_face[t]]
        # Direction of travel of h: the cell of p is on the left and q is on
        # the right, so h runs along the bisector in direction rot90(p - q).
        dx, dy = (py - qy), -(px - qx)     # (p - q) is the left normal
        norm = (dx * dx + dy * dy) ** 0.5
        dx, dy = dx / norm, dy / norm
        if o == INFINITY and d == INFINITY:      # a full line (collinear sites)
            mx, my = (px + qx) / 2.0, (py + qy) / 2.0
            return ((mx - far * dx, my - far * dy), (mx + far * dx, my + far * dy))
        if o == INFINITY:                        # incoming ray
            vx, vy = self.vertices[d]
            return (vx - far * dx, vy - far * dy), (vx, vy)
        vx, vy = self.vertices[o]                # outgoing ray
        return (vx, vy), (vx + far * dx, vy + far * dy)

    def segments(self, far):
        """One clipped segment per undirected Voronoi edge."""
        twin = self.he_twin
        return [self.edge_segment(h, far) for h in range(len(twin)) if h < twin[h]]

    # ---- structural validation -------------------------------------------
    def validate(self):
        """Check all DCEL invariants; return a list of error strings."""
        errors = []
        origin, twin = self.he_origin, self.he_twin
        nxt, prv, face = self.he_next, self.he_prev, self.he_face
        m = len(twin)
        for h in range(m):
            if twin[twin[h]] != h or twin[h] == h:
                errors.append("twin is not an involution at %d" % h)
            if prv[nxt[h]] != h or nxt[prv[h]] != h:
                errors.append("next/prev mismatch at %d" % h)
            if face[nxt[h]] != face[h]:
                errors.append("face changes along next at %d" % h)
            if origin[nxt[h]] != origin[twin[h]]:
                errors.append("next does not start at destination of %d" % h)
            if face[twin[h]] == face[h]:
                errors.append("edge %d has the same cell on both sides" % h)
        seen = 0
        for f in range(len(self.sites)):
            cyc = self.cell(f)
            seen += len(cyc)
            if any(face[h] != f for h in cyc):
                errors.append("cell %d contains a foreign half-edge" % f)
        if seen != m:
            errors.append("cells cover %d of %d half-edges" % (seen, m))
        for v, h in enumerate(self.vertex_edge):
            if origin[h] != v:
                errors.append("vertex_edge[%d] does not leave the vertex" % v)
        # Euler's formula on the sphere (the vertex at infinity closes the
        # diagram).  It applies when the diagram is connected, i.e. when at
        # least one finite vertex exists.
        if self.vertices:
            v_count = len(self.vertices) + 1
            if v_count - m // 2 + len(self.sites) != 2:
                errors.append("Euler characteristic is not 2")
        return errors


def build_dcel(mesh, sites):
    """Convert the quad-edge mesh into the Voronoi DCEL in O(n) time."""
    dcel = VoronoiDCEL(sites)
    onext, org = mesh.onext, mesh.org
    xs, ys = mesh.xs, mesh.ys
    nq = len(onext)
    if mesh.hull_edge < 0:
        return dcel

    def lnext(e):
        r = onext[(e & -4) | ((e + 3) & 3)]
        return (r & -4) | ((r + 1) & 3)

    # 1. Label the face to the left of every directed Delaunay edge.  The
    #    outer face becomes the Voronoi vertex at infinity; every bounded
    #    face is a triangle and becomes the Voronoi vertex at its circumcenter.
    left = [_UNSET] * nq
    start = mesh.hull_edge ^ 2
    e = start
    while True:
        left[e] = INFINITY
        e = lnext(e)
        if e == start:
            break

    vertices, vertex_sites = dcel.vertices, dcel.vertex_sites
    alive = mesh.alive_edges()
    for a in alive:
        if left[a] != _UNSET:
            continue
        b = lnext(a)
        c = lnext(b)
        if lnext(c) != a:
            raise AssertionError("bounded Delaunay face is not a triangle")
        i, j, k = org[a], org[b], org[c]
        v = len(vertices)
        left[a] = left[b] = left[c] = v
        vertices.append(circumcenter(xs[i], ys[i], xs[j], ys[j], xs[k], ys[k]))
        vertex_sites.append((i, j, k))

    # 2. One Voronoi half-edge per directed Delaunay edge e = (p -> q): the
    #    dual of e, travelling from the face right of e to the face left of
    #    e, which keeps the cell of p on its left.
    hid = [-1] * nq
    for h, a in enumerate(alive):
        hid[a] = h
    m = len(alive)
    he_origin = [0] * m
    he_twin = [0] * m
    he_next = [0] * m
    he_prev = [0] * m
    he_face = [0] * m
    face_edge = dcel.face_edge
    vertex_edge = [-1] * len(vertices)
    for h, a in enumerate(alive):
        o = left[a ^ 2]
        he_origin[h] = o
        he_twin[h] = hid[a ^ 2]
        n_ = hid[onext[a]]
        he_next[h] = n_
        he_prev[n_] = h
        p = org[a]
        he_face[h] = p
        face_edge[p] = h
        if o >= 0:
            vertex_edge[o] = h
    dcel.he_origin = he_origin
    dcel.he_twin = he_twin
    dcel.he_next = he_next
    dcel.he_prev = he_prev
    dcel.he_face = he_face
    dcel.vertex_edge = vertex_edge
    dcel.chain = [hid[a] for a in mesh.chain]
    return dcel
