"""Robust geometric predicates (orientation and in-circle tests).

Both predicates are evaluated in two stages:

1. A fast floating-point evaluation together with a forward error bound
   (the "stage A" static filters of Shewchuk, 1997).  If the magnitude of the
   computed determinant exceeds the bound, its sign is provably correct.
2. Otherwise the determinant is re-evaluated *exactly* with rational
   arithmetic.  Every IEEE double is a rational number, so
   ``fractions.Fraction`` reproduces the true sign with no rounding at all.

Consequently the predicates never return a wrong sign, and a result of 0
means the input is *truly* degenerate (three collinear points or four
cocircular points).  The divide-and-conquer algorithm only uses strict
inequalities, so true degeneracies are resolved consistently instead of
corrupting the topology.
"""

from fractions import Fraction

_EPS = 2.0 ** -53
_CCW_BOUND = (3.0 + 16.0 * _EPS) * _EPS
_ICC_BOUND = (10.0 + 96.0 * _EPS) * _EPS


def make_predicates(xs, ys, exact=True):
    """Return ``(orient, incircle, stats)`` closures over coordinate arrays.

    With ``exact=False`` the plain floating-point determinants are returned
    with no filter and no fallback.  That mode exists only for the
    robustness experiment (experiments/run_naive_predicates.py).

    ``orient(a, b, c)``  > 0  iff sites a, b, c make a counter-clockwise turn.
    ``incircle(a, b, c, d)`` > 0 iff site d lies strictly inside the circle
    through a, b, c (which must be in counter-clockwise order).

    Arguments are indices into ``xs`` / ``ys``.  ``stats`` is a two-element
    list counting how often the exact fallback was needed for each predicate.
    """
    stats = [0, 0]
    if not exact:
        return _naive_orient(xs, ys), _naive_incircle(xs, ys), stats

    def orient_exact(a, b, c):
        ax, ay = Fraction(xs[a]), Fraction(ys[a])
        bx, by = Fraction(xs[b]), Fraction(ys[b])
        cx, cy = Fraction(xs[c]), Fraction(ys[c])
        det = (ax - cx) * (by - cy) - (ay - cy) * (bx - cx)
        return (det > 0) - (det < 0)

    def orient(a, b, c):
        cx = xs[c]
        cy = ys[c]
        left = (xs[a] - cx) * (ys[b] - cy)
        right = (ys[a] - cy) * (xs[b] - cx)
        det = left - right
        bound = _CCW_BOUND * (abs(left) + abs(right))
        if det > bound or -det > bound:
            return det
        stats[0] += 1
        return orient_exact(a, b, c)

    def incircle_exact(a, b, c, d):
        dx, dy = Fraction(xs[d]), Fraction(ys[d])
        adx, ady = Fraction(xs[a]) - dx, Fraction(ys[a]) - dy
        bdx, bdy = Fraction(xs[b]) - dx, Fraction(ys[b]) - dy
        cdx, cdy = Fraction(xs[c]) - dx, Fraction(ys[c]) - dy
        det = ((adx * adx + ady * ady) * (bdx * cdy - cdx * bdy)
               + (bdx * bdx + bdy * bdy) * (cdx * ady - adx * cdy)
               + (cdx * cdx + cdy * cdy) * (adx * bdy - bdx * ady))
        return (det > 0) - (det < 0)

    def incircle(a, b, c, d):
        dx = xs[d]
        dy = ys[d]
        adx = xs[a] - dx
        ady = ys[a] - dy
        bdx = xs[b] - dx
        bdy = ys[b] - dy
        cdx = xs[c] - dx
        cdy = ys[c] - dy
        bdxcdy = bdx * cdy
        cdxbdy = cdx * bdy
        cdxady = cdx * ady
        adxcdy = adx * cdy
        adxbdy = adx * bdy
        bdxady = bdx * ady
        alift = adx * adx + ady * ady
        blift = bdx * bdx + bdy * bdy
        clift = cdx * cdx + cdy * cdy
        det = (alift * (bdxcdy - cdxbdy)
               + blift * (cdxady - adxcdy)
               + clift * (adxbdy - bdxady))
        bound = _ICC_BOUND * ((abs(bdxcdy) + abs(cdxbdy)) * alift
                              + (abs(cdxady) + abs(adxcdy)) * blift
                              + (abs(adxbdy) + abs(bdxady)) * clift)
        if det > bound or -det > bound:
            return det
        stats[1] += 1
        return incircle_exact(a, b, c, d)

    return orient, incircle, stats


def _naive_orient(xs, ys):
    def orient(a, b, c):
        return (xs[a] - xs[c]) * (ys[b] - ys[c]) - (ys[a] - ys[c]) * (xs[b] - xs[c])
    return orient


def _naive_incircle(xs, ys):
    def incircle(a, b, c, d):
        dx, dy = xs[d], ys[d]
        adx, ady = xs[a] - dx, ys[a] - dy
        bdx, bdy = xs[b] - dx, ys[b] - dy
        cdx, cdy = xs[c] - dx, ys[c] - dy
        return ((adx * adx + ady * ady) * (bdx * cdy - cdx * bdy)
                + (bdx * bdx + bdy * bdy) * (cdx * ady - adx * cdy)
                + (cdx * cdx + cdy * cdy) * (adx * bdy - bdx * ady))
    return incircle


def circumcenter(ax, ay, bx, by, cx, cy):
    """Circumcenter of a non-degenerate triangle, as floats.

    Coordinates are translated so that ``a`` is the origin, which keeps the
    computation well conditioned.  If the floating-point denominator
    vanishes (an extremely thin triangle) the centre is recomputed exactly.
    """
    ux, uy = bx - ax, by - ay
    vx, vy = cx - ax, cy - ay
    d = 2.0 * (ux * vy - uy * vx)
    if d != 0.0:
        ul = ux * ux + uy * uy
        vl = vx * vx + vy * vy
        return (ax + (vy * ul - uy * vl) / d, ay + (ux * vl - vx * ul) / d)
    fax, fay = Fraction(ax), Fraction(ay)
    fux, fuy = Fraction(bx) - fax, Fraction(by) - fay
    fvx, fvy = Fraction(cx) - fax, Fraction(cy) - fay
    fd = 2 * (fux * fvy - fuy * fvx)
    ful = fux * fux + fuy * fuy
    fvl = fvx * fvx + fvy * fvy
    return (float(fax + (fvy * ful - fuy * fvl) / fd),
            float(fay + (fux * fvl - fvx * ful) / fd))
