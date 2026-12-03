#!/usr/bin/env python3
"""Chapter 18 Phase 2 -- Essay 2: tropical Bezout by epsilon-nudge,
recomputed in exact rational arithmetic.

Curves (min-plus, the book's convention throughout):
  * the tropical line with vertex v:  min(x - vx, y - vy, 0);
  * the smooth conic of Chapter 2: heights c(i, j) = i^2 + j^2 on
    the degree-2 triangle with c(1, 1) bumped to 5/2.  Its
    subdivision (4 unit triangles) is recomputed with scipy's
    ConvexHull and asserted against Day 1's; vertices are then
    solved exactly with Fractions.

Stable intersection (Morrison's nudge definition, as the brief
states it): translate one curve by eps * w (w a generic integer
direction), take the ordinary transverse intersections, and let
eps -> 0.  Intersection points of two PL graphs with vertices
shifted by eps*w are affine in eps while the combinatorial type
is constant, so the limit is computed EXACTLY by evaluating at
two values of eps and extrapolating linearly -- and asserted
constant-type by a third value.

Checks:
  1. two lines sharing the east ray: for three generic nudge
     directions, exactly one transverse point, multiplicity 1,
     limit (0, 0).  Total 1 = 1 * 1.
  2. line at (1, 0) vs the conic (already transverse): exactly
     the points (0, -1) and (-3/2, -5/2), multiplicity 1 each.
     Total 2 = 1 * 2.
  3. the same line moved to the origin, sharing the bounded
     segment (-1,-1) -- (-3/2,-3/2) with the conic: for four
     generic nudge directions, exactly two transverse points,
     limits exactly the segment's endpoints, multiplicity 1
     each.  Total 2 = 1 * 2.
  4. Exercise 7 dual-area check: at every conic vertex, every
     pair of incident edge directions has |det| = 1, equal to
     the normalized area |det(p2 - p1, p3 - p1)| of the dual
     triangle -- all four dual triangles are unit, so all
     twelve determinants are 1.  Also asserted: the central
     vertex's direction set is {(1,1), (-1,0), (0,-1)}
     (referee S2: the draft printed the subdivision triangle's
     directions there), and balancing holds at every vertex.
"""
from fractions import Fraction as F
from itertools import combinations

import numpy as np
from scipy.spatial import ConvexHull

# ---------------- the smooth conic, exactly ----------------

PTS = [(i, j) for i in range(3) for j in range(3) if i + j <= 2]
HEIGHTS = {p: F(p[0] ** 2 + p[1] ** 2) for p in PTS}
HEIGHTS[(1, 1)] = F(5, 2)


def subdivision():
    lifted = np.array([[i, j, float(HEIGHTS[(i, j)])]
                       for (i, j) in PTS])
    hull = ConvexHull(lifted)
    faces = set()
    for simplex, eq in zip(hull.simplices, hull.equations):
        if eq[2] < -1e-9:  # lower face
            faces.add(tuple(sorted(PTS[k] for k in simplex)))
    return faces


def face_vertex(face):
    (i1, j1), (i2, j2), (i3, j3) = face
    # c1 + i1 x + j1 y = c2 + i2 x + j2 y ; = c3 + ...
    a11, a12 = F(i1 - i2), F(j1 - j2)
    a21, a22 = F(i1 - i3), F(j1 - j3)
    b1 = HEIGHTS[face[1]] - HEIGHTS[face[0]]
    b2 = HEIGHTS[face[2]] - HEIGHTS[face[0]]
    det = a11 * a22 - a12 * a21
    x = (b1 * a22 - b2 * a12) / det
    y = (a11 * b2 - a21 * b1) / det
    # verify: the three face terms tie and are the global min
    vals = {p: HEIGHTS[p] + p[0] * x + p[1] * y for p in PTS}
    m = min(vals.values())
    assert all(vals[p] == m for p in face)
    assert sum(1 for v in vals.values() if v == m) == 3
    return (x, y)


def primitive(dx, dy):
    from math import gcd
    g = gcd(abs(dx), abs(dy))
    return (dx // g, dy // g)


def conic_cells():
    """Cells of the conic: ('seg', p, q) and ('ray', p, dir),
    all exact.  Ray directions are chosen by the tie test: from
    the vertex, step in the candidate direction and check that
    the two dual terms still tie for the minimum."""
    faces = subdivision()
    expected = {((0, 0), (0, 1), (1, 0)), ((1, 0), (1, 1), (2, 0)),
                ((0, 1), (0, 2), (1, 1)), ((0, 1), (1, 0), (1, 1))}
    assert faces == expected, faces
    verts = {f: face_vertex(f) for f in faces}
    assert verts[((0, 0), (0, 1), (1, 0))] == (F(-1), F(-1))
    assert verts[((1, 0), (1, 1), (2, 0))] == (F(-3), F(-3, 2))
    assert verts[((0, 1), (0, 2), (1, 1))] == (F(-3, 2), F(-3))
    assert verts[((0, 1), (1, 0), (1, 1))] == (F(-3, 2), F(-3, 2))
    cells = []
    # bounded edges: pairs of faces sharing a subdivision edge
    for f1, f2 in combinations(sorted(faces), 2):
        shared = set(f1) & set(f2)
        if len(shared) == 2:
            cells.append(('seg', verts[f1], verts[f2],
                          tuple(sorted(shared))))
    # rays: subdivision edges on the big triangle's boundary
    big = [(0, 0), (2, 0), (0, 2)]
    boundary = set()
    for a, b in combinations(big, 2):
        steps = max(abs(a[0] - b[0]), abs(a[1] - b[1]))
        for k in range(steps):
            p = (a[0] + (b[0] - a[0]) * k // steps,
                 a[1] + (b[1] - a[1]) * k // steps)
            q = (a[0] + (b[0] - a[0]) * (k + 1) // steps,
                 a[1] + (b[1] - a[1]) * (k + 1) // steps)
            boundary.add(tuple(sorted((p, q))))
    for f in faces:
        for e in combinations(sorted(f), 2):
            if tuple(sorted(e)) in boundary:
                p, q = e
                d = primitive(q[1] - p[1], -(q[0] - p[0]))
                v = verts[f]
                chosen = None
                for cand in (d, (-d[0], -d[1])):
                    pt = (v[0] + F(cand[0], 2), v[1] + F(cand[1], 2))
                    vals = {pp: HEIGHTS[pp] + pp[0] * pt[0]
                            + pp[1] * pt[1] for pp in PTS}
                    m = min(vals.values())
                    if vals[p] == m and vals[q] == m:
                        chosen = cand
                        break
                assert chosen is not None
                cells.append(('ray', v, chosen, tuple(sorted(e))))
    return cells, verts


def line_cells(vertex):
    vx, vy = vertex
    return [('ray', (vx, vy), d, None)
            for d in ((1, 0), (0, 1), (-1, -1))]


# ---------------- exact PL intersection ----------------

def cell_param(cell):
    """Return (p, d, tmax): points p + t d, t in [0, tmax]
    (tmax None = infinity), d primitive."""
    if cell[0] == 'ray':
        return cell[1], cell[2], None
    _, p, q, _ = cell
    dx, dy = q[0] - p[0], q[1] - p[1]
    # lattice length: dx, dy are Fractions; primitive integer dir
    from math import gcd
    # scale to integers
    den = dx.denominator * dy.denominator
    ix, iy = int(dx * den), int(dy * den)
    g = gcd(abs(ix), abs(iy))
    d = (ix // g, iy // g)
    # tmax: p + t d = q  -> t = dx / d[0] if d[0] else dy / d[1]
    tmax = dx / d[0] if d[0] != 0 else dy / d[1]
    assert tmax > 0
    return p, d, tmax


def intersect_cells(c1, c2):
    """All intersections of two cells.  Returns a list of
    (point, multiplicity) for transverse crossings; asserts no
    overlapping (collinear positive-length) intersection occurs
    -- the nudge positions are generic, so any overlap is a bug
    or a non-generic direction."""
    p1, d1, t1 = cell_param(c1)
    p2, d2, t2 = cell_param(c2)
    det = d1[0] * d2[1] - d1[1] * d2[0]
    if det == 0:
        # parallel: check collinearity
        ex, ey = p2[0] - p1[0], p2[1] - p1[1]
        if ex * d1[1] - ey * d1[0] == 0:
            raise AssertionError(f"collinear cells: {c1} {c2}")
        return []
    # p1 + t d1 = p2 + s d2
    ex, ey = p2[0] - p1[0], p2[1] - p1[1]
    t = (ex * d2[1] - ey * d2[0]) / F(det)
    s = (ex * d1[1] - ey * d1[0]) / F(det)
    if t < 0 or s < 0:
        return []
    if t1 is not None and t > t1:
        return []
    if t2 is not None and s > t2:
        return []
    pt = (p1[0] + t * d1[0], p1[1] + t * d1[1])
    return [(pt, abs(det))]


def intersect_curves(cells1, cells2):
    out = []
    for c1 in cells1:
        for c2 in cells2:
            out.extend(intersect_cells(c1, c2))
    return out


def shift_cells(cells, delta):
    dx, dy = delta
    out = []
    for c in cells:
        if c[0] == 'ray':
            out.append(('ray', (c[1][0] + dx, c[1][1] + dy),
                        c[2], c[3]))
        else:
            out.append(('seg', (c[1][0] + dx, c[1][1] + dy),
                        (c[2][0] + dx, c[2][1] + dy), c[3]))
    return out


def nudged_limits(cells_fixed, cells_moved, w):
    """Intersect at eps = 1/10, 1/20, 1/40; assert the point set
    is affine in eps (same count, linear extrapolation from the
    first two values matches the third) and return the limits
    with multiplicities."""
    results = []
    for eps in (F(1, 10), F(1, 20), F(1, 40)):
        moved = shift_cells(cells_moved, (eps * w[0], eps * w[1]))
        pts = intersect_curves(cells_fixed, moved)
        results.append(sorted(pts))
    (p10, p20, p40) = results
    assert len(p10) == len(p20) == len(p40), (p10, p20, p40)
    limits = []
    for (a, ma), (b, mb), (c, mc) in zip(p10, p20, p40):
        assert ma == mb == mc
        # affine: value at eps and eps/2 -> limit = 2*b - a (per
        # coordinate); check against eps/4: 2*c - b == limit too
        lim = (2 * b[0] - a[0], 2 * b[1] - a[1])
        assert (2 * c[0] - b[0], 2 * c[1] - b[1]) == lim
        limits.append((lim, ma))
    return limits


def main():
    conic, verts = conic_cells()
    print(f"conic: {len(conic)} cells "
          f"({sum(1 for c in conic if c[0] == 'seg')} bounded, "
          f"{sum(1 for c in conic if c[0] == 'ray')} rays)")
    # balancing + direction sets at every vertex
    from collections import defaultdict
    at_vertex = defaultdict(list)
    for c in conic:
        p, d, _ = cell_param(c)
        at_vertex[p].append(d)
        if c[0] == 'seg':
            p2, d2, t2 = cell_param(c)
            at_vertex[c[2]].append((-d[0], -d[1]))
    for v, ds in at_vertex.items():
        assert len(ds) == 3
        assert (sum(d[0] for d in ds), sum(d[1] for d in ds)) == (0, 0), \
            (v, ds)
    central = (F(-3, 2), F(-3, 2))
    assert sorted(at_vertex[central]) == [(-1, 0), (0, -1), (1, 1)], \
        at_vertex[central]
    print("balancing holds at all 4 vertices; central vertex "
          "directions are (1,1), (-1,0), (0,-1) (referee S2)")

    # ---- Exercise 7: |det| = normalized dual area, everywhere ----
    for f, v in verts.items():
        p1, p2, p3 = f
        area2 = abs((p2[0] - p1[0]) * (p3[1] - p1[1])
                    - (p2[1] - p1[1]) * (p3[0] - p1[0]))
        assert area2 == 1  # unit triangle
        ds = at_vertex[v]
        for d1, d2 in combinations(ds, 2):
            assert abs(d1[0] * d2[1] - d1[1] * d2[0]) == area2
    print("Exercise 7 check: at all 4 vertices, all 12 pairwise "
          "|det| = 1 = normalized area of the dual unit triangle")

    # ---- case 1: two lines sharing the east ray ----
    l1 = line_cells((F(0), F(0)))
    l2 = line_cells((F(-1), F(0)))
    for w in ((0, 1), (1, 1), (-1, 2)):
        lims = nudged_limits(l1, l2, w)
        assert lims == [((F(0), F(0)), 1)], (w, lims)
    print("case 1: shared east ray -> one stable point (0,0), "
          "mult 1, for 3 nudge directions.  Total 1 = 1*1")

    # ---- case 2: line at (1,0) vs conic, transverse ----
    l3 = line_cells((F(1), F(0)))
    pts = sorted(intersect_curves(l3, conic))
    assert pts == [((F(-3, 2), F(-5, 2)), 1),
                   ((F(0), F(-1)), 1)], pts
    assert sum(m for _, m in pts) == 2
    print("case 2: line at (1,0) meets the conic transversely "
          "at (0,-1) and (-3/2,-5/2), mult 1 each.  Total 2 = 1*2")

    # ---- case 3: line at the origin shares a segment ----
    l0 = line_cells((F(0), F(0)))
    seg = [c for c in conic if c[0] == 'seg'
           and {c[1], c[2]} == {(F(-1), F(-1)),
                                 (F(-3, 2), F(-3, 2))}]
    assert len(seg) == 1
    # the segment lies on the line's (-1,-1) ray: both endpoints
    # are positive multiples of (-1,-1) from the origin
    for pt in (seg[0][1], seg[0][2]):
        assert pt[0] == pt[1] and pt[0] < 0
    # (1, 1) is NOT used: it is parallel to the shared segment,
    # so the "nudge" slides along the overlap and the intersection
    # stays non-transverse -- not a generic direction for case 3.
    for w in ((1, 0), (0, 1), (1, 2), (2, 1)):
        lims = nudged_limits(conic, l0, w)
        assert sorted(lims) == [((F(-3, 2), F(-3, 2)), 1),
                                 ((F(-1), F(-1)), 1)], (w, lims)
    print("case 3: shared bounded segment -> nudge limits are "
          "exactly its endpoints (-1,-1), (-3/2,-3/2), mult 1 "
          "each, for 4 nudge directions.  Total 2 = 1*2")
    print("ALL BEZOUT ASSERTIONS PASSED")


if __name__ == "__main__":
    main()
