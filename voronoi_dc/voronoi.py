"""Public entry point: points in, Voronoi DCEL out."""

from .dcel import build_dcel
from .delaunay import triangulate


def prepare_sites(points):
    """Sort lexicographically and merge exact duplicates.

    Returns ``(sites, input_index)`` where ``sites[i]`` is the i-th distinct
    point and ``input_index[i]`` is the position of (the first copy of) that
    point in ``points``.
    """
    order = sorted(range(len(points)), key=lambda i: (points[i][0], points[i][1]))
    sites, input_index = [], []
    last = None
    for i in order:
        p = (float(points[i][0]), float(points[i][1]))
        if p != last:
            sites.append(p)
            input_index.append(i)
            last = p
    return sites, input_index


def build_voronoi(points, return_mesh=False, exact=True):
    """Build the Voronoi diagram of ``points`` by divide and conquer.

    ``points`` is any sequence of (x, y) pairs.  The result is a
    :class:`~voronoi_dc.dcel.VoronoiDCEL` whose face ``i`` is the cell of
    ``dcel.sites[i]`` (sites are the distinct input points in x-sorted
    order; ``dcel.input_index`` maps them back to the input).
    """
    sites, input_index = prepare_sites(points)
    xs = [p[0] for p in sites]
    ys = [p[1] for p in sites]
    mesh = triangulate(xs, ys, exact)
    dcel = build_dcel(mesh, sites)
    dcel.input_index = input_index
    if return_mesh:
        return dcel, mesh
    return dcel
