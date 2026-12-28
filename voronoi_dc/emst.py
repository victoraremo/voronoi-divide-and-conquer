"""Euclidean minimum spanning tree: greedy Kruskal on the Delaunay edges,
plus an O(n^2) Prim baseline on the complete graph for verification."""

import math


class UnionFind:
    """Disjoint sets with union by size and path halving."""

    __slots__ = ("parent", "size", "components")

    def __init__(self, n):
        self.parent = list(range(n))
        self.size = [1] * n
        self.components = n

    def find(self, x):
        parent = self.parent
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        if self.size[ra] < self.size[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        self.size[ra] += self.size[rb]
        self.components -= 1
        return True


def kruskal(n, edges, sites):
    """Kruskal's algorithm on an explicit edge list.

    Returns ``(tree_edges, total_length)``.  Edges are ranked by squared
    length (monotone in length, and free of square-root rounding).
    """
    def sq_len(e):
        (ax, ay), (bx, by) = sites[e[0]], sites[e[1]]
        return (ax - bx) ** 2 + (ay - by) ** 2

    uf = UnionFind(n)
    tree = []
    total = 0.0
    for w, (a, b) in sorted((sq_len(e), e) for e in edges):
        if uf.union(a, b):
            tree.append((a, b))
            total += math.sqrt(w)
            if len(tree) == n - 1:
                break
    return tree, total


def emst_from_dcel(dcel):
    """EMST of the sites of a Voronoi DCEL in O(n log n)."""
    return kruskal(dcel.num_sites, dcel.delaunay_edges(), dcel.sites)


def prim_complete_graph(sites):
    """Brute-force MST of the complete Euclidean graph, O(n^2) time."""
    n = len(sites)
    if n == 0:
        return [], 0.0
    inf = float("inf")
    best = [inf] * n
    link = [-1] * n
    in_tree = [False] * n
    best[0] = 0.0
    tree = []
    total = 0.0
    for _ in range(n):
        u = -1
        bu = inf
        for v in range(n):
            if not in_tree[v] and best[v] < bu:
                bu = best[v]
                u = v
        in_tree[u] = True
        if link[u] >= 0:
            a, b = link[u], u
            tree.append((a, b) if a < b else (b, a))
            total += math.sqrt(bu)
        ux, uy = sites[u]
        for v in range(n):
            if not in_tree[v]:
                d = (sites[v][0] - ux) ** 2 + (sites[v][1] - uy) ** 2
                if d < best[v]:
                    best[v] = d
                    link[v] = u
    return tree, total
