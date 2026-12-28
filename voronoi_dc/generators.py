"""Point-set generators for tests and experiments (all deterministic)."""

import math
import random


def uniform(n, seed=0):
    rng = random.Random(seed)
    return [(rng.random(), rng.random()) for _ in range(n)]


def gaussian_clusters(n, seed=0, clusters=8):
    rng = random.Random(seed)
    centres = [(rng.random(), rng.random()) for _ in range(clusters)]
    out = []
    for _ in range(n):
        cx, cy = rng.choice(centres)
        out.append((rng.gauss(cx, 0.03), rng.gauss(cy, 0.03)))
    return out


def grid(side):
    """side x side integer lattice: every unit square is a cocircular quadruple
    and every row/column is collinear."""
    return [(float(i), float(j)) for i in range(side) for j in range(side)]


def collinear(n, kind="horizontal"):
    if kind == "horizontal":
        return [(float(i), 0.0) for i in range(n)]
    if kind == "vertical":
        return [(0.0, float(i)) for i in range(n)]
    return [(float(i), 2.0 * i + 1.0) for i in range(n)]     # oblique line


def circle(n, radius=1.0):
    """n points intended to be cocircular.  Rounding puts most of them a few
    ulps off the circle, which is the nastiest near-degenerate case."""
    return [(radius * math.cos(2 * math.pi * i / n),
             radius * math.sin(2 * math.pi * i / n)) for i in range(n)]


def exact_cocircular():
    """Integer points lying *exactly* on the circle x^2 + y^2 = 25^2 * 13^2."""
    r2 = 325 * 325
    pts = []
    for x in range(-325, 326):
        y2 = r2 - x * x
        y = math.isqrt(y2)
        if y * y == y2:
            pts.append((float(x), float(y)))
            if y:
                pts.append((float(x), float(-y)))
    return pts


def with_duplicates(n, seed=0):
    pts = uniform(n, seed)
    return pts + pts[: n // 3]


def integer_lattice_random(n, side=12, seed=0):
    """Random points on a coarse integer lattice: many collinear triples,
    cocircular quadruples and duplicates at once."""
    rng = random.Random(seed)
    return [(float(rng.randrange(side)), float(rng.randrange(side))) for _ in range(n)]
