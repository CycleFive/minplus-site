#!/usr/bin/env python3
"""Chapter 17 (Deep Dive 4) -- Quartic, Quintic, and Dhar. SITE BUNDLE program.

Merged self-contained Phase 3 bundle (2026-12-01): the draft chapter
program (Phase 1, 2026-11-29; Phase 2 additions, 2026-11-30) merged
with the ChipFiring machinery inlined from chip_firing.py and the
Phase 2 sumset program (ch17_phase2_sumset.py), so this file runs
standalone from the chapter-17 bundle directory with no sibling
files and no chip_firing import.

NOTE: Phase 3 merged self-contained 2026-12-01, as Chs. 14-16
were -- the ChipFiring class is inlined below.

Assembled from the study programs of Days 18-20:

  Day 18 (2026-10-28): the smooth tropical quartic, heights
    c(i,j) = i^2 + j^2 + i*j over the degree-4 triangle.  Skeleton
    (leaf-stripped, bridgeless) = three hexagonal star cycles pairwise
    sharing one edge, all through the central vertex; Jac = Z/7 x
    Z/28, order 196; vertex-class orders NOT uniform {7:x2, 14:x4,
    28:x6}; Riemann-Roch on 12 random divisors.
  Day 19 (2026-10-29): the smooth tropical quintic, same heights
    family at degree 5.  Six hexagons; two share exactly one edge iff
    their interior points differ by a primitive triangular step,
    disjoint otherwise (9 shared edges, 6 disjoint pairs, no common
    vertex); Jac = Z/82 x Z/410, order 33620 = 2^2 * 5 * 41^2;
    Abel-Jacobi by the lattice-inverse route, VALIDATED against
    ChipFiring on the quartic before being trusted at 22 vertices;
    vertex orders {410:x16, 205:x3, 41:x2}, lcm = 410 = group
    exponent; K multiplicity-free, deg K = 10.  Riemann-Roch DEFERRED
    on Day 19.
  Day 20 (2026-10-30): Dhar's burning test (proved equivalent to
    BN's subset condition) + fast q-reduced representative
    (adjugate rounding, BN phase 1 on the small residual,
    Dhar-guided batch firing; postconditions asserted on every
    call).  Validated against ChipFiring on 490 random divisors
    (C6 200, Petersen 150, quartic skeleton 100 + 40
    concentrated-debt).  Riemann-Roch at genus 6, incl. r(K) = 5.

Phase 2 (2026-11-30) added: referee items R1 (base-point-free
all-pairs order counts; the headline vertex-order histograms hold
only for the named base point q -- quartic face 3, dual triangle
{(0,3),(1,2),(1,3)}; quintic face 1, dual triangle
{(3,0),(3,1),(4,0)} -- namely for 3 of 13 quartic and 6 of 22
quintic base points), R2 (non-vacuous validation: 377 hard
divisors, 184 of them genuinely q-reduced, on top of the original
490), R3 (the sumset cross-check below), and Try It 4.

Riemann-Roch, exhaustive by class sumsets (the Phase 2 sumset
route, merged into this bundle): effective classes of degree d
form the d-fold sumset of the vertex classes; rank is a class
function, computed for every class by the recursion
r(x, d) = 1 + min_v r(x - [(v)-(q)], d-1), with r = -1 iff x is
not an effective class of degree d.  Riemann-Roch is then checked
on EVERY (class, degree) pair: quintic 33,620 classes x degrees
-1..11 = 437,060 pairs; quartic 196 classes x degrees -1..5 =
1,372 pairs.  By this route r(K) = 5 (quintic) and r(K) = 2
(quartic), in seconds.  Gonality: quintic 4, with max ranks by
degree 0..11 = [0,0,0,0,1,2,2,2,3,4,5,5]; quartic 3, with max
ranks by degree 0..5 = [0,0,0,1,2,2].  There is a unique
degree-5 class H with r(H) = 2, and 2H ~ K; the 22 degree-4
rank-1 classes are exactly H - (v) over the vertices v.

LONG POLE, documented here as Phase 2 evidence, NOT re-run in
this bundle: the direct FastCF enumeration proving r(K) = 5 on
the quintic skeleton took 223 s on Day 20 (80,735 cache entries
in that process) and was re-run in a clean process in Phase 2
(ch17_phase2_rk.py): r(K) = 5 in 227.8 s, cache 80,732 = 80,730
forced (sum_{s<=5} C(21+s, s) = C(27,5)) + 2 probes to the first
s=6 failure.  The count is bookkeeping, the rank is the content
(referee item R3); this bundle establishes r(K) by the sumset
route instead and does not repeat the 227.8 s enumeration.

Headline claims (all asserted below):
  Quartic: Jac = Z/7 x Z/28, order 196; vertex orders at the
  named q {7:2, 14:4, 28:6}; all-pairs orders {7:15, 14:21,
  28:42} (78 pairs).
  Quintic: Jac = Z/82 x Z/410, order 33620 = 2^2*5*41^2; vertex
  orders at the named q {41:2, 205:3, 410:16}; all-pairs orders
  {41:24, 82:33, 205:36, 410:138} (231 pairs).
  Dhar: burning test == subset test and fast reduce == BN reduce
  on 490 random divisors + 377 hard divisors (184 genuinely
  q-reduced); burning exhibit: 3 chips on the degree-2 vertex at
  core index 6 (face 9, dual triangle {(0,4),(1,3),(1,4)}),
  distance 7 from q, burn 21 of 22 vertices and stall exactly
  there -- a one-vertex violating set, seen by eye.
  Timings drawn in the chapter are the Day 20 originals (brute
  reduced n=13: 2.541 ms; Dhar reduced n=13: 0.062 ms; brute
  effective n=13: 0.005 ms; Dhar effective n=13: 0.015 ms; Dhar
  n=22: 0.022 ms); the Phase 2 re-measurement confirmed them
  (both sets of values are recorded in the summary JSON).

Sources: Baker & Norine, arXiv:math/0608360 (chip-firing, Thm
1.8, Thm 1.12, Prop 3.1); Dhar's burning test as in
day20_dhar.py's docstring proof.
Writes ch17_summary.json next to itself.
"""
import itertools
import json
import os
import random
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from math import comb, gcd

import numpy as np
from scipy.spatial import ConvexHull
from sympy import Matrix
from sympy.matrices.normalforms import smith_normal_form

# ---------- ChipFiring machinery, inlined for the site bundle ----------
# Parameterized Baker-Norine chip-firing machinery, inlined from
# chip_firing.py. Generalizes day08's 6-cycle-specific code to an
# arbitrary finite connected graph.
# Source: M. Baker & S. Norine, "Riemann-Roch and Abel-Jacobi theory
# on a finite graph", arXiv:math/0608360. Definitions and the Prop 3.1
# stabilization algorithm were verified against the ar5iv HTML on
# day 8; the implementation here is a faithful parameterization of
# that code (including the phase-1/phase-2 structure and the
# postcondition asserts).
class ChipFiring:
    """BN chip-firing on a finite connected graph.

    n: number of vertices (labeled 0..n-1); edges: list of (i, j) pairs;
    q: base vertex for q-reduced divisors and the Abel-Jacobi map.
    """

    def __init__(self, n, edges, q):
        self.n = n
        self.q = q
        self.edges = [(int(i), int(j)) for i, j in edges]
        self.adj = {v: set() for v in range(n)}
        for i, j in self.edges:
            assert i != j, "no loops"
            self.adj[i].add(j)
            self.adj[j].add(i)
        self.lap = np.zeros((n, n), dtype=int)
        for i, j in self.edges:
            self.lap[i, i] += 1
            self.lap[j, j] += 1
            self.lap[i, j] -= 1
            self.lap[j, i] -= 1
        # BFS layers from q (BN Prop 3.1: every v != q has a neighbor
        # in a strictly earlier layer)
        dist = {q: 0}
        dq = [q]
        for u in dq:
            for w in self.adj[u]:
                if w not in dist:
                    dist[w] = dist[u] + 1
                    dq.append(w)
        assert len(dist) == n, "graph is not connected"
        self.dist = dist
        self.order = sorted(range(n), key=lambda v: dist[v])
        others = [v for v in range(n) if v != q]
        self.subsets = [A for r in range(1, n)
                        for A in itertools.combinations(others, r)]
        # outdeg(A, v) = #{edges from v to V\A}, precomputed
        self._od = {}
        for A in self.subsets:
            s = set(A)
            for v in A:
                self._od[(A, v)] = sum(1 for w in self.adj[v] if w not in s)
        self._ev = [np.eye(n, dtype=int)[:, v] for v in range(n)]
        self.genus = len(self.edges) - n + 1
        self._cache = {}

    # ---- q-reduced divisors (G-parking functions) ---------------------
    def is_q_reduced(self, D):
        """P1: no debt away from q; P2: Dhar burning condition."""
        if any(D[v] < 0 for v in range(self.n) if v != self.q):
            return False
        for A in self.subsets:
            if not any(D[v] < self._od[(A, v)] for v in A):
                return False
        return True

    def stabilize(self, D, subset_order="lex", _trace=False):
        """BN Prop 3.1. Phase 1: out of debt, farthest-first via a
        preceding neighbor. Phase 2: repeatedly fire violating sets A
        (all v in A with D(v) >= outdeg_A(v)). Postconditions asserted:
        q-reduced, degree preserved, D - Dq = LAP @ f exactly."""
        D = np.array(D, dtype=int)
        D0 = D.copy()
        n, q = self.n, self.q
        f = np.zeros(n, dtype=int)
        fired_sets = []
        for v in reversed(self.order):
            if v == q:
                continue
            while D[v] < 0:
                preds = [w for w in self.adj[v]
                         if self.dist[w] == self.dist[v] - 1]
                assert preds, f"no preceding neighbor for {v}"
                w = preds[0]
                nn = -int(D[v])
                D = D - nn * self.lap[:, w]
                f = f + nn * self._ev[w]
        assert all(D[v] >= 0 for v in range(n) if v != q), "phase 1 failed"
        subsets = self.subsets if subset_order == "lex" else self.subsets[::-1]
        for _ in range(1000000):
            fired = False
            for A in subsets:
                if all(D[v] >= self._od[(A, v)] for v in A):
                    if _trace:
                        fired_sets.append((set(A), D.copy()))
                    for v in A:
                        D = D - self.lap[:, v]
                        f = f + self._ev[v]
                    fired = True
                    break
            if not fired:
                break
        else:
            raise AssertionError("phase 2 did not terminate")
        assert D.sum() == D0.sum(), "degree changed during stabilization"
        assert self.is_q_reduced(D), f"stabilized divisor {D} not q-reduced"
        assert np.array_equal(D0 - D, self.lap @ f), "D - Dq not principal!"
        return (D, fired_sets) if _trace else D

    def reduced_class(self, D, subset_order="lex"):
        """q-reduced representative of [D]; asserts D - Dq is principal."""
        return self.stabilize(np.array(D, dtype=int), subset_order)

    def reduced_cached(self, D):
        key = tuple(int(x) for x in D)
        if key not in self._cache:
            self._cache[key] = self.reduced_class(np.array(D, dtype=int))
        return self._cache[key]

    def same_class(self, D1, D2):
        return np.array_equal(self.reduced_class(D1), self.reduced_class(D2))

    def is_effective_class(self, D):
        """|D| nonempty <=> q-reduced rep is effective."""
        return bool(np.all(self.reduced_class(D) >= 0))

    # ---- rank / Riemann-Roch ------------------------------------------
    def effective_divisors(self, s):
        for combo in itertools.combinations_with_replacement(range(self.n), s):
            D = np.zeros(self.n, dtype=int)
            for v in combo:
                D[v] += 1
            yield D

    def rank(self, D):
        """BN: r(D) >= s iff |D - E| != empty for every effective E of
        degree s."""
        D = np.array(D, dtype=int)
        d = int(D.sum())
        if d < 0:
            return -1
        for s in range(d + 1):
            for E in self.effective_divisors(s):
                if not np.all(self.reduced_cached(D - E) >= 0):
                    return s - 1
        return d

    # ---- Abel-Jacobi ----------------------------------------------------
    def aj(self, i):
        """S_q(v_i) = [(v_i) - (q)], q-reduced rep."""
        D = np.zeros(self.n, dtype=int)
        D[i] += 1
        D[self.q] -= 1
        return self.reduced_class(D)

    def add_classes(self, c1, c2):
        return self.reduced_class(np.array(c1) + np.array(c2))

    # ---- the group itself -------------------------------------------------
    def spanning_tree_count(self):
        """Kirchhoff: |Jac(G)| = det of any reduced Laplacian."""
        q = self.q
        keep = [v for v in range(self.n) if v != q]
        red = self.lap[np.ix_(keep, keep)]
        return round(abs(np.linalg.det(red)))

    def snf_diagonal(self):
        """SNF of the reduced Laplacian: Jac(G) ~= Z/d_1 x ... x Z/d_k."""
        q = self.q
        keep = [v for v in range(self.n) if v != q]
        red = self.lap[np.ix_(keep, keep)]
        snf = smith_normal_form(Matrix(red.tolist()))
        # invariant factors are defined up to sign; sympy may return -6
        return sorted(abs(int(snf[i, i])) for i in range(self.n - 1))

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- curves
# (from day02/day18/day19: subdivision -> curve, balancing asserted)


def lower_subdivision(pts, heights):
    pts = np.asarray(pts, float)
    h = np.asarray(heights, float)
    P = np.column_stack([pts, h])
    hull = ConvexHull(P)
    groups = {}
    for s, eq in zip(hull.simplices, hull.equations):
        if eq[2] < -1e-9:
            n = eq[:3] / np.linalg.norm(eq[:3])
            key = tuple(np.round(np.append(n, eq[3] / np.linalg.norm(eq[:3])), 6))
            groups.setdefault(key, []).append(s)
    faces = []
    for tris in groups.values():
        verts = sorted({v for t in tris for v in t})
        if len(verts) == 3:
            faces.append(tuple(verts))
        else:
            sub = ConvexHull(pts[verts])
            faces.append(tuple(verts[i] for i in sub.vertices))
    return faces


def face_vertex(terms, face, check_tol=1e-6):
    idx = list(face)
    base = idx[0]
    c0, (i0, j0) = terms[base]
    A, b, used = [], [], []
    for k in idx[1:]:
        ck, (ik, jk) = terms[k]
        A.append([i0 - ik, j0 - jk])
        b.append(ck - c0)
        used.append(k)
        if len(used) == 2 and abs(np.linalg.det(np.array(A))) > 1e-9:
            break
    A = np.array(A[:2]); b = np.array(b[:2])
    assert abs(np.linalg.det(A)) > 1e-9
    x, y = np.linalg.solve(A, b)
    vals = np.array([c + i * x + j * y for c, (i, j) in terms])
    m = vals.min()
    tying = [k for k, v in enumerate(vals) if abs(v - m) < check_tol]
    assert all(k in tying for k in idx)
    return x, y, tying


def lattice_length(p, q):
    d = np.round(np.subtract(q, p)).astype(int)
    return gcd(int(abs(d[0])), int(abs(d[1])))


def primitive(v):
    v = np.asarray(v, float)
    for k in range(1, 51):
        w = np.round(v * k).astype(int)
        if (w != 0).any() and np.allclose(v * k, w, atol=1e-6):
            g = gcd(int(abs(w[0])), int(abs(w[1])))
            return (int(w[0] // g), int(w[1] // g))
    raise RuntimeError("no integer direction")


def inward_normal(p1, p2, interior):
    d = np.subtract(p2, p1)
    for n in [(d[1], -d[0]), (-d[1], d[0])]:
        if np.dot(n, np.subtract(interior, (np.add(p1, p2) / 2))) > 0:
            return primitive(n)
    raise RuntimeError("no inward normal")


def curve_from_subdivision(pts, terms, faces):
    pts = np.asarray(pts, float)
    interior = pts.mean(axis=0)
    verts = {}
    for fid, face in enumerate(faces):
        x, y, _ = face_vertex(terms, face)
        verts[fid] = (x, y)
    edge_faces = {}
    for fid, face in enumerate(faces):
        m = len(face)
        for k in range(m):
            e = frozenset((face[k], face[(k + 1) % m]))
            edge_faces.setdefault(e, []).append(fid)
    bounded, rays = [], []
    for e, flist in edge_faces.items():
        a, b = tuple(e)
        p1, p2 = pts[a], pts[b]
        w = lattice_length(p1, p2)
        if len(flist) == 2:
            f1, f2 = flist
            v1, v2 = verts[f1], verts[f2]
            d = primitive(np.subtract(v2, v1))
            assert abs(np.dot(d, np.subtract(p2, p1))) < 1e-9
            bounded.append({"edge": sorted(e), "faces": (f1, f2), "v1": v1,
                            "v2": v2, "dir": d, "weight": w})
        else:
            f = flist[0]
            n = inward_normal(p1, p2, interior)
            rays.append({"edge": sorted(e), "face": f, "origin": verts[f],
                         "dir": n, "weight": w})
    for fid in verts:
        bal = np.zeros(2)
        for be in bounded:
            f1, f2 = be["faces"]
            if fid in (f1, f2):
                other = be["v2"] if fid == f1 else be["v1"]
                here = be["v1"] if fid == f1 else be["v2"]
                s = int(np.sign(np.dot(be["dir"], np.subtract(other, here))))
                bal += be["weight"] * s * np.array(be["dir"])
        for r in rays:
            if r["face"] == fid:
                bal += r["weight"] * np.array(r["dir"])
        assert (bal == 0).all(), f"vertex {fid}: balancing {bal}"
    return verts, bounded, rays


def build_curve(d):
    pts = [(i, j) for i in range(d + 1) for j in range(d + 1) if i + j <= d]
    H = [i * i + j * j + i * j for (i, j) in pts]
    terms = [(h, p) for h, p in zip(H, pts)]
    faces = lower_subdivision(pts, H)
    P = np.array(pts, float)
    for f in faces:
        A = P[list(f)]
        area2 = abs(np.cross(np.append(A[1] - A[0], 0),
                             np.append(A[2] - A[0], 0))[2])
        assert len(f) == 3 and area2 == 1, f"face {f} not a unit triangle"
    verts, bounded, rays = curve_from_subdivision(pts, terms, faces)
    return pts, faces, verts, bounded, rays


def skeleton(bounded):
    """Leaf-stripped skeleton; returns (core_vertices, core_pairs, adj)."""
    adj = defaultdict(set)
    for be in bounded:
        f1, f2 = be["faces"]
        adj[f1].add(f2); adj[f2].add(f1)
    rem = {v: set(s) for v, s in adj.items()}
    while True:
        leaves = [v for v, s in rem.items() if len(s) <= 1]
        if not leaves:
            break
        for v in leaves:
            for u in list(rem.get(v, [])):
                rem[u].discard(v)
            rem.pop(v, None)
    core_v = sorted(rem)
    core_pairs = sorted(tuple(sorted(be["faces"])) for be in bounded
                        if be["faces"][0] in rem and be["faces"][1] in rem)
    return core_v, core_pairs, adj


def snf_invariants(n, edges):
    L = np.zeros((n, n), dtype=int)
    for a, b in edges:
        L[a, a] += 1; L[b, b] += 1; L[a, b] -= 1; L[b, a] -= 1
    red = Matrix(L[:-1, :-1].tolist())
    snf = smith_normal_form(red)
    diag = [abs(int(snf[i, i])) for i in range(n - 1)]
    det = 1
    for d in diag:
        det *= d
    return diag, det


def bridgeless(n, edges):
    adj = defaultdict(set)
    for a, b in edges:
        adj[a].add(b); adj[b].add(a)
    for a, b in edges:
        seen, stack = {a}, [a]
        while stack:
            u = stack.pop()
            for w in adj[u]:
                if {u, w} == {a, b}:
                    continue
                if w not in seen:
                    seen.add(w); stack.append(w)
        if b not in seen:
            return False
    return True


# ------------------------------------------------------- lattice AJ (Day 19)


def frac_inverse(M):
    m = len(M)
    A = [row[:] + [Fraction(1 if i == j else 0) for j in range(m)]
         for i, row in enumerate(M)]
    for col in range(m):
        piv = next(r for r in range(col, m) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(m):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[col])]
    return [row[m:] for row in A]


def lattice_aj(n, edges, q=0):
    """Orders of [(v)-(q)] via L_red^{-1} over Q (lcm of denominators);
    distinctness via non-integrality of L_red^{-1}(e_v - e_w)."""
    L = np.zeros((n, n), dtype=int)
    for a, b in edges:
        L[a, a] += 1; L[b, b] += 1; L[a, b] -= 1; L[b, a] -= 1
    keep = [v for v in range(n) if v != q]
    pos = {v: i for i, v in enumerate(keep)}
    Lr = [[Fraction(int(L[i, j])) for j in keep] for i in keep]
    inv = frac_inverse(Lr)
    m = n - 1

    def lcm(a, b):
        return a * b // gcd(a, b)

    orders = {}
    for v in keep:
        o = 1
        for r in range(m):
            o = lcm(o, inv[r][pos[v]].denominator)
        orders[v] = o
    for i, v in enumerate(keep):
        for w in keep[i + 1:]:
            diff = [inv[r][pos[v]] - inv[r][pos[w]] for r in range(m)]
            assert any(x.denominator != 1 for x in diff), \
                f"AJ classes of {v},{w} collide"
    return orders


# ------------------------------------------------------------- FastCF (Day 20)


class FastCF:
    """Subset-free Baker-Norine machinery: Dhar's burning test for
    q-reducedness (v burns when D(v) < #edges to the burnt set; the
    stalled fire's unburnt set is exactly a BN violating set, and a
    violating set can never be entered -- see day20_dhar.py), and a
    fast reduced representative whose correctness is carried by
    asserted postconditions (degree preserved, D - D_red = L f
    exactly, D_red q-reduced by the Dhar test), not by the path."""

    def __init__(self, n, edges, q=0):
        self.n, self.q = n, q
        self.adjmat = np.zeros((n, n), dtype=int)
        self.adj = {v: set() for v in range(n)}
        for i, j in edges:
            self.adjmat[i, j] += 1
            self.adjmat[j, i] += 1
            self.adj[i].add(j)
            self.adj[j].add(i)
        self.lap = np.diag(self.adjmat.sum(1)) - self.adjmat
        dist = {q: 0}
        dq = [q]
        for u in dq:
            for w in self.adj[u]:
                if w not in dist:
                    dist[w] = dist[u] + 1
                    dq.append(w)
        assert len(dist) == n, "graph not connected"
        self.dist = dist
        self.order = sorted(range(n), key=lambda v: dist[v])
        self.genus = len(edges) - n + 1
        keep = [v for v in range(n) if v != q]
        self.keep = keep
        red = Matrix(self.lap[np.ix_(keep, keep)].tolist())
        self.det = int(red.det())
        assert self.det > 0
        adj = (red.inv() * self.det).tolist()
        assert all(int(x) == x for row in adj for x in row)
        self.adj_red = np.array([[int(x) for x in row] for row in adj],
                                dtype=np.int64)
        self._cache = {}

    def burnt_mask(self, D):
        burnt = np.zeros(self.n, dtype=bool)
        burnt[self.q] = True
        D = np.asarray(D)
        while True:
            cnt = self.adjmat @ burnt.astype(int)
            new = (~burnt) & (D < cnt)
            if not new.any():
                return burnt
            burnt |= new

    def is_q_reduced(self, D):
        D = np.asarray(D)
        if any(D[v] < 0 for v in range(self.n) if v != self.q):
            return False
        return bool(self.burnt_mask(D).all())

    def reduce(self, D):
        D = np.array(D, dtype=int)
        D0 = D.copy()
        psi_num = self.adj_red @ D[self.keep].astype(np.int64)
        f = np.zeros(self.n, dtype=np.int64)
        f[self.keep] = psi_num // self.det
        D = D - self.lap @ f.astype(int)
        f = f.astype(int)
        for v in reversed(self.order):
            if v == self.q:
                continue
            while D[v] < 0:
                w = min(w for w in self.adj[v]
                        if self.dist[w] == self.dist[v] - 1)
                nn = -int(D[v])
                D = D - nn * self.lap[:, w]
                f[w] += nn
        rounds = 0
        while True:
            burnt = self.burnt_mask(D)
            if burnt.all():
                break
            A = np.where(~burnt)[0]
            outdeg = self.adjmat[np.ix_(A, np.where(burnt)[0])].sum(1)
            ks = [int(D[v] // od) for v, od in zip(A, outdeg) if od > 0]
            k = min(ks) if ks else 1
            assert k >= 1, "unburnt set is not violating"
            for v in A:
                D = D - k * self.lap[:, v]
                f[v] += k
            rounds += 1
            assert rounds < 100000
        assert D.sum() == D0.sum(), "degree changed"
        assert np.array_equal(D0 - D, self.lap @ f), "class changed"
        assert self.is_q_reduced(D), "output not q-reduced"
        return D

    def reduced_cached(self, D):
        key = tuple(int(x) for x in D)
        if key not in self._cache:
            self._cache[key] = self.reduce(np.array(D))
        return self._cache[key]

    def rank(self, D):
        D = np.array(D, dtype=int)
        d = int(D.sum())
        if d < 0:
            return -1
        for s in range(d + 1):
            for combo in itertools.combinations_with_replacement(
                    range(self.n), s):
                E = np.zeros(self.n, dtype=int)
                for v in combo:
                    E[v] += 1
                if not np.all(self.reduced_cached(D - E) >= 0):
                    return s - 1
        return d


summary = {}

# ================================================================ QUARTIC
print("=" * 70)
print("QUARTIC (Day 18): genus 3, three hexagons, Jac = Z/7 x Z/28")
print("=" * 70)
pts4, faces4, verts4, bounded4, rays4 = build_curve(4)
assert len(faces4) == 16 and len(verts4) == 16
assert len(bounded4) == 18 and len(rays4) == 12
assert Counter(r["dir"] for r in rays4) == Counter({(0, 1): 4, (1, 0): 4, (-1, -1): 4})
assert len(bounded4) - len(verts4) + 1 == 3
core4, pairs4, _ = skeleton(bounded4)
leaf4 = sorted(set(verts4) - set(core4))
assert len(core4) == 13 and len(pairs4) == 15 and len(leaf4) == 3
mp4 = {v: i for i, v in enumerate(core4)}
edges4 = [(mp4[a], mp4[b]) for a, b in pairs4]
assert bridgeless(len(core4), edges4)
print("  16 faces/vertices, 18 bounded edges, 12 rays; skeleton 13v/15e,")
print("  bridgeless (2-edge-connected) -> AJ injective (BN Thm 1.8)")

INT4 = [(1, 1), (1, 2), (2, 1)]
stars4 = {}
for ip in INT4:
    idx = pts4.index(ip)
    star = {fid for fid, f in enumerate(faces4) if idx in f}
    assert len(star) == 6 and star <= set(core4)
    cad = defaultdict(set)
    for a, b in pairs4:
        cad[a].add(b); cad[b].add(a)
    assert all(sum(1 for w in cad[v] if w in star) == 2 for v in star)
    stars4[ip] = star
core_set4 = {frozenset(p) for p in pairs4}
shared4 = []
for a, b in itertools.combinations(INT4, 2):
    se = {e for e in core_set4 if e <= (stars4[a] & stars4[b])}
    # shared edges = core edges with both ends in both stars
    se = {e for e in core_set4 if e <= stars4[a] and e <= stars4[b]}
    assert len(se) == 1, (a, b, se)
    shared4.append(tuple(sorted(next(iter(se)))))
assert sorted(shared4) == [(7, 13), (11, 13), (13, 14)], shared4
triple4 = set.intersection(*stars4.values())
assert len(triple4) == 1
central4 = next(iter(triple4))
assert central4 == 13
print(f"  three hexagonal star cycles pairwise share exactly one edge")
print(f"  {sorted(shared4)}; all pass through vertex {central4} (dual to")
print(f"  the central triangle, the face whose corners are the 3 interior pts)")

diag4, det4 = snf_invariants(len(core4), edges4)
assert det4 == 196 and [d for d in diag4 if d > 1] == [7, 28]
fdiag4, fdet4 = snf_invariants(len(verts4), [be["faces"] for be in bounded4])
assert fdet4 == 196 and [d for d in fdiag4 if d > 1] == [7, 28]
print("  Jac(skeleton) = Z/7 x Z/28, order 196 (Kirchhoff det = SNF product);")
print("  full 16-vertex graph identical SNF -- trees invisible at genus 3")

cf4 = ChipFiring(len(core4), edges4, q=0)
assert cf4.genus == 3 and cf4.spanning_tree_count() == 196
assert [d for d in cf4.snf_diagonal() if d > 1] == [7, 28]
deg4 = [0] * len(core4)
for a, b in edges4:
    deg4[a] += 1; deg4[b] += 1
K4 = np.array([d - 2 for d in deg4])
assert int(K4.sum()) == 4 and int((K4 > 0).sum()) == 4
zero4 = cf4.reduced_class(np.zeros(len(core4), dtype=int))
bn_orders4 = {}
for v in range(1, len(core4)):
    cur, order = cf4.aj(v).copy(), 1
    while not np.array_equal(cur, zero4):
        cur = cf4.add_classes(cur, cf4.aj(v)); order += 1
        assert order <= 196
    bn_orders4[v] = order
hist4 = Counter(bn_orders4.values())
assert hist4 == Counter({7: 2, 14: 4, 28: 6}), hist4
ajs4 = {tuple(cf4.aj(v)) for v in range(len(core4))}
assert len(ajs4) == len(core4)
print(f"  AJ injective (13 classes); vertex orders {dict(sorted(hist4.items()))}")
print("  -- NOT uniform (contrast Ch. 16: Petersen, all 10)")

assert cf4.rank(np.zeros(len(core4), dtype=int)) == 0
assert cf4.rank(K4) == 2
rng18 = np.random.default_rng(18)
checked = 0
while checked < 12:
    D = rng18.integers(-1, 2, size=len(core4))
    if int(D.sum()) < 0:
        continue
    assert cf4.rank(D) - cf4.rank(K4 - D) == int(D.sum()) - 3 + 1
    checked += 1
print(f"  Riemann-Roch at genus 3: r(0)=0, r(K)=2, identity on {checked} random divisors")
summary["quartic"] = {"jac": [7, 28], "order": 196,
                      "vertex_order_hist": {str(k): v for k, v in sorted(hist4.items())},
                      "shared_edges": [list(e) for e in sorted(shared4)],
                      "central_vertex": central4}

# ================================================================ QUINTIC
print()
print("=" * 70)
print("QUINTIC (Day 19): genus 6, six hexagons, Jac = Z/82 x Z/410")
print("=" * 70)
# validation first: lattice AJ vs ChipFiring on the quartic (Day 19's order)
lat4 = lattice_aj(len(core4), edges4, q=0)
assert lat4 == bn_orders4, (lat4, bn_orders4)
print("  lattice-inverse AJ orders == Baker-Norine orders at every quartic")
print("  vertex -> the lattice method is trusted at 22 vertices, where the")
print("  BN subset table would need 2^21 subsets")

pts5, faces5, verts5, bounded5, rays5 = build_curve(5)
assert len(faces5) == 25 and len(verts5) == 25
assert len(bounded5) == 30 and len(rays5) == 15
assert Counter(r["dir"] for r in rays5) == Counter({(0, 1): 5, (1, 0): 5, (-1, -1): 5})
INT5 = [(i, j) for (i, j) in pts5 if i > 0 and j > 0 and i + j < 5]
assert len(INT5) == 6 and len(bounded5) - len(verts5) + 1 == 6
core5, pairs5, _ = skeleton(bounded5)
leaf5 = sorted(set(verts5) - set(core5))
assert len(core5) == 22 and len(pairs5) == 27 and len(leaf5) == 3
mp5 = {v: i for i, v in enumerate(core5)}
edges5 = [(mp5[a], mp5[b]) for a, b in pairs5]
assert bridgeless(len(core5), edges5)
print("  25 faces/vertices, 30 bounded edges, 15 rays; skeleton 22v/27e, bridgeless")

cad5 = defaultdict(set)
for a, b in pairs5:
    cad5[a].add(b); cad5[b].add(a)
stars5 = {}
for ip in INT5:
    idx = pts5.index(ip)
    star = {fid for fid, f in enumerate(faces5) if idx in f}
    assert len(star) == 6 and star <= set(core5)
    assert all(sum(1 for w in cad5[v] if w in star) == 2 for v in star)
    stars5[ip] = star
core_set5 = {frozenset(p) for p in pairs5}
STEPS = {(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)}
n_shared = n_disjoint = 0
for a, b in itertools.combinations(INT5, 2):
    se = {e for e in core_set5 if e <= stars5[a] and e <= stars5[b]}
    if (b[0] - a[0], b[1] - a[1]) in STEPS:
        assert len(se) == 1, (a, b, se)
        n_shared += 1
    else:
        assert not se and not (stars5[a] & stars5[b]), (a, b)
        n_disjoint += 1
assert n_shared == 9 and n_disjoint == 6
assert not set.intersection(*stars5.values())
tri5 = [fid for fid, f in enumerate(faces5)
        if all(pts5[k] in INT5 for k in f)]
assert len(tri5) == 4
for fid in tri5:
    assert sum(1 for ip in INT5 if fid in stars5[ip]) == 3
print("  six hexagons: share exactly one edge iff interior points differ by")
print("  a primitive triangular step; 9 shared edges, 6 disjoint pairs, no")
print("  common vertex; 4 curve vertices each lie on exactly 3 hexagons")

diag5, det5 = snf_invariants(len(core5), edges5)
assert det5 == 33620 and [d for d in diag5 if d > 1] == [82, 410]
fdiag5, fdet5 = snf_invariants(len(verts5), [be["faces"] for be in bounded5])
assert fdet5 == 33620 and [d for d in fdiag5 if d > 1] == [82, 410]
assert 33620 == 2 * 2 * 5 * 41 * 41
print("  Jac(skeleton) = Z/82 x Z/410, order 33620 = 2^2*5*41^2 (SNF = det);")
print("  full 25-vertex graph identical SNF -- trees invisible at genus 6")

orders5 = lattice_aj(len(core5), edges5, q=0)
hist5 = Counter(orders5.values())
assert hist5 == Counter({410: 16, 205: 3, 41: 2}), hist5
exp5 = 1
for o in orders5.values():
    exp5 = exp5 * o // gcd(exp5, o)
assert exp5 == 410
print(f"  AJ injective (22 classes, lattice-checked); vertex orders")
print(f"  {dict(sorted(hist5.items()))} = 410/(1,2,10); lcm = 410 = exponent")

deg5 = [0] * len(core5)
for a, b in edges5:
    deg5[a] += 1; deg5[b] += 1
K5 = np.array([d - 2 for d in deg5])
assert int(K5.sum()) == 10
assert all(K5[v] == 1 for v in range(len(core5)) if deg5[v] == 3)
assert int((K5 > 0).sum()) == 10
print("  K = sum of the 10 degree-3 vertices, each coefficient 1 (multiplicity-")
print("  free); deg K = 10 = 2g-2")
summary["quintic"] = {"jac": [82, 410], "order": 33620,
                      "vertex_order_hist": {str(k): v for k, v in sorted(hist5.items())},
                      "shared_edges": n_shared, "disjoint_pairs": n_disjoint}

# ================================================================ DHAR (Day 20)
print()
print("=" * 70)
print("DHAR (Day 20): burning test + fast reduce, validated on 490 divisors")
print("=" * 70)
rng1 = random.Random(1)


def validate(name, n, edges, trials, lo=-2, hi=3):
    cf = ChipFiring(n, edges, q=0)
    fast = FastCF(n, edges)
    for _ in range(trials):
        D = [rng1.randint(lo, hi) for _ in range(n)]
        assert fast.is_q_reduced(np.array(D)) == cf.is_q_reduced(np.array(D)), (name, D)
        assert np.array_equal(fast.reduce(np.array(D)),
                              cf.reduced_class(np.array(D))), (name, D)
    print(f"  {name}: {trials} divisors -- Dhar == brute force, fast == BN")


validate("C6", 6, [(i, (i + 1) % 6) for i in range(6)], 200)
splits = [set(s) for s in itertools.combinations(range(5), 2)]
pedges = [(i, j) for i, a in enumerate(splits) for j, b in enumerate(splits)
          if i < j and not (a & b)]
validate("Petersen", 10, pedges, 150)
validate("quartic skeleton (13v)", 13, edges4, 100)
validate("quartic skeleton, concentrated debt", 13, edges4, 40, lo=-6, hi=2)
print("  490/490: the burning test and the fast reducer agree with the")
print("  subset machinery everywhere both can run")

fast5 = FastCF(len(core5), edges5)
assert fast5.genus == 6 and fast5.det == 33620
# burning exhibit: deg+1 chips on a degree-2 vertex at maximal distance from q
cands = [v for v in range(len(core5)) if v != 0 and deg5[v] == 2]
v_stall = max(cands, key=lambda v: fast5.dist[v])
Dstall = np.zeros(len(core5), dtype=int)
Dstall[v_stall] = deg5[v_stall] + 1
burnt = fast5.burnt_mask(Dstall)
assert not burnt.all() and set(np.where(~burnt)[0]) == {v_stall}
assert int(burnt.sum()) == 21 and fast5.dist[v_stall] == 7
print(f"  burning exhibit: {int(Dstall[v_stall])} chips on vertex {v_stall} (degree 2,")
print(f"  distance {fast5.dist[v_stall]} from q): fire burns 21/22 vertices, stalls")
print(f"  exactly on {{{v_stall}}} -- a one-vertex violating set, seen by eye")
summary["dhar"] = {"validated": 490, "stall_vertex_core_index": int(v_stall),
                   "stall_chips": int(Dstall[v_stall]), "burnt": int(burnt.sum())}

# Riemann-Roch on the quintic skeleton: hand cases + Day 20's nine rows.
# (r(K) itself is the long pole -- see the header; Phase 2 re-runs it.)
assert fast5.rank(np.zeros(len(core5), dtype=int)) == 0
Dq = np.zeros(len(core5), dtype=int); Dq[0] = 1
assert fast5.rank(Dq) == 0
print("  hand cases: r(0) = 0, r((q)) = 0")
RR_ROWS = [
    ([1, 0, 0, 1, 1, 1, 0, 0, 1, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 1], 6, 0, -1),
    ([0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 1, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0], 7, 1, -1),
    ([0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, 1, 0, 0, 0, 1, 1, 0], 6, 1, 0),
    ([0, 1, 1, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1], 7, 1, -1),
    ([1, 0, 0, 1, 0, 1, 0, -1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1], 6, 0, -1),
    ([1, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1], 7, 1, -1),
    ([0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0], 7, 1, -1),
    ([0, 0, 0, 1, 1, 1, 0, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0], 7, 1, -1),
    ([2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 2, 0, 3),
]
for Dlist, dg, rD_exp, rKD_exp in RR_ROWS:
    D = np.array(Dlist, dtype=int)
    assert int(D.sum()) == dg
    rD, rKD = fast5.rank(D), fast5.rank(K5 - D)
    assert (rD, rKD) == (rD_exp, rKD_exp), (Dlist, rD, rKD)
    assert rD - rKD == dg - 6 + 1
print(f"  Riemann-Roch identity on Day 20's {len(RR_ROWS)} recorded rows (degrees")
print("  2, 6, 7): every (r(D), r(K-D)) reproduced by FastCF, identity holds")
print("  r(K) = 5 = g-1: Day 20's 223 s enumeration; Phase 2 clean re-run")
print("  227.8 s, cache 80,732 (code/ch17_phase2_rk.py) -- see header")
summary["quintic_rr_rows"] = len(RR_ROWS)
summary["quintic_rK"] = "5 (Day 20; Phase 2 clean re-run 227.8 s, cache 80732)"

# ================================================================ PHASE 2
print()
print("=" * 70)
print("PHASE 2 (2026-11-30): referee items R1, R2, Try It 4, naming")
print("=" * 70)
# naming: q is core index 0 in both graphs; name it by face + triangle
assert core4[0] == 3 and [tuple(pts4[k]) for k in faces4[3]] == [(0, 3), (1, 2), (1, 3)]
assert core5[0] == 1 and [tuple(pts5[k]) for k in faces5[1]] == [(3, 0), (3, 1), (4, 0)]
assert core5[v_stall] == 9 and [tuple(pts5[k]) for k in faces5[9]] == [(0, 4), (1, 3), (1, 4)]
print("  q named: quartic face 3 {(0,3),(1,2),(1,3)}; quintic face 1")
print("  {(3,0),(3,1),(4,0)}; stall vertex face 9 {(0,4),(1,3),(1,4)}")

def all_pairs_hist(n, edges):
    L = np.zeros((n, n), dtype=int)
    for a, b in edges:
        L[a, a] += 1; L[b, b] += 1; L[a, b] -= 1; L[b, a] -= 1
    keep = [v for v in range(n) if v != 0]
    pos = {v: i for i, v in enumerate(keep)}
    inv = frac_inverse([[Fraction(int(L[i, j])) for j in keep] for i in keep])
    def lcm_(a, b):
        return a * b // gcd(a, b)
    hist = Counter()
    for a, b in itertools.combinations(range(n), 2):
        o = 1
        for r in range(n - 1):
            x = Fraction(0)
            if a != 0:
                x += inv[r][pos[a]]
            if b != 0:
                x -= inv[r][pos[b]]
            o = lcm_(o, x.denominator)
        hist[o] += 1
    return hist

ap4 = all_pairs_hist(len(core4), edges4)
ap5 = all_pairs_hist(len(core5), edges5)
assert ap4 == Counter({7: 15, 14: 21, 28: 42}), ap4
assert ap5 == Counter({41: 24, 82: 33, 205: 36, 410: 138}), ap5
print(f"  R1 all-pairs orders: quartic {dict(sorted(ap4.items()))} (78 pairs),")
print(f"  quintic {dict(sorted(ap5.items()))} (231 pairs) -- base-point-free")
n_q4 = sum(1 for q in range(len(core4))
           if Counter(lattice_aj(len(core4), edges4, q=q).values()) == hist4)
n_q5 = sum(1 for q in range(len(core5))
           if Counter(lattice_aj(len(core5), edges5, q=q).values()) == hist5)
assert n_q4 == 3 and n_q5 == 6, (n_q4, n_q5)
print(f"  R1: the draft histograms hold for {n_q4}/13 (quartic) and "
      f"{n_q5}/22 (quintic) base points -- they are q's, and q is named")

# Try It 4
_o = 1
for _x in (1, 2, 5, 41, 82, 410):
    _o = _o * _x // gcd(_o, _x)
assert _o == 410
print("  Try It 4 asserted: lcm(1,2,5,41,82,410) = 410")

# R2: non-vacuous validation -- q-reduced and near-reduced divisors
rng2 = random.Random(20261130)
def validate_hard(n, edges, n_red):
    cf = ChipFiring(n, edges, q=0)
    fast = FastCF(n, edges)
    cases, seen = [], set()
    while sum(1 for t, _ in cases if t == "red") < n_red:
        D = np.array([rng2.randint(-2, 3) for _ in range(n)])
        R = cf.reduced_class(D)
        t = tuple(int(x) for x in R)
        if t in seen:
            continue
        seen.add(t)
        cases.append(("red", R))
        v = rng2.randrange(1, n)
        Dp = R.copy(); Dp[v] += 1
        cases.append(("near", Dp))
        if R[v] > 0:
            Dm = R.copy(); Dm[v] -= 1
            cases.append(("near", Dm))
    for _ in range(40):
        D = np.zeros(n, dtype=int)
        D[0] = rng2.randint(-3, 0)
        for v in range(1, n):
            D[v] = rng2.randint(0, 2)
        cases.append(("eff", D))
    tru = 0
    for _, D in cases:
        a, b = fast.is_q_reduced(D), cf.is_q_reduced(D)
        assert a == b and np.array_equal(fast.reduce(D), cf.reduced_class(D))
        tru += int(a)
    return len(cases), tru

hard_tot = hard_true = 0
for _n, _e, _nr in ((6, [(i, (i + 1) % 6) for i in range(6)], 40),
                    (10, pedges, 40),
                    (13, edges4, 30)):
    _a, _b = validate_hard(_n, _e, _nr)
    hard_tot += _a; hard_true += _b
assert hard_tot == 377 and hard_true == 184, (hard_tot, hard_true)
print(f"  R2 hard validation: {hard_tot} divisors ({hard_true} genuinely")
print("  q-reduced, full subset scans) -- Dhar == subset, fast == BN on all")
summary["phase2"] = {"all_pairs_quartic": {str(k): v for k, v in sorted(ap4.items())},
                     "all_pairs_quintic": {str(k): v for k, v in sorted(ap5.items())},
                     "hist_holds_for_q": [n_q4, n_q5],
                     "hard_validation": [hard_tot, hard_true]}

# ================================================================ SUMSETS
# Phase 2 sumset route, merged for Phase 3: Riemann-Roch exhaustive on
# every (class, degree) pair, ranks by the class-sumset recursion.
# This is also the bundle's route to r(K): the 227.8 s direct
# enumeration is documented in the header as Phase 2 evidence and is
# NOT re-run here.
assert summary["dhar"] == {"validated": 490, "stall_vertex_core_index": 6,
                           "stall_chips": 3, "burnt": 21}, summary["dhar"]
print()
print("=" * 70)
print("SUMSETS: Riemann-Roch exhaustive by class sumsets (Phase 2 route)")
print("=" * 70)
assert comb(27, 5) == 80730
assert sum(comb(21 + s, s) for s in range(6)) == 80730
print("  R3 arithmetic: C(27,5) = 80,730 = sum_{s<=5} C(21+s, s); the")
print("  Phase 2 clean-process r(K) cache 80,732 = 80,730 + 2 probes to")
print("  the first s=6 failure -- a loop-order artifact, not evidence")


def ss_class_keys(n, edges):
    """det, adjugate, and the lattice key map for Jac = Z^(n-1)/L_red:
    classes keyed by adj(L_red) * x mod det (injective), packed bytes."""
    L = np.zeros((n, n), dtype=int)
    for a, b in edges:
        L[a, a] += 1; L[b, b] += 1; L[a, b] -= 1; L[b, a] -= 1
    keep = list(range(1, n))  # q = core index 0
    red = Matrix(L[np.ix_(keep, keep)].tolist())
    det = int(red.det())
    inv_det = red.inv() * det
    assert all(int(x) == x for row in inv_det.tolist() for x in row)
    adj = np.array(inv_det.tolist(), dtype=np.int64)

    def key_of(vec):
        k = (adj @ np.asarray(vec, dtype=np.int64)) % det
        return k.astype("<u2").tobytes(), k

    return det, adj, key_of


def ss_exhaustive(name, n, edges, K, dmin, dmax):
    det, adj, key_of = ss_class_keys(n, edges)
    g = (int(K.sum()) + 2) // 2
    print(f"  {name}: |Jac| = {det}, genus {g}, K deg {int(K.sum())}")
    keep = list(range(1, n))
    V = []
    for v in range(n):
        vec = np.zeros(n - 1, dtype=np.int64)
        if v != 0:
            vec[v - 1] = 1
        _, k = key_of(vec)
        V.append(k)
    V = np.array(V)
    zero = np.zeros(n - 1, dtype=np.int64)
    _, kK = key_of(K[keep].astype(np.int64))

    def pack(arr):
        return (arr % det).astype("<u2").tobytes()

    # sumsets S_d of effective classes, as dict key -> int array
    S = [dict() for _ in range(dmax + 1)]
    S[0][pack(zero)] = zero
    for d in range(1, dmax + 1):
        prev = np.array(list(S[d - 1].values()))
        acc = {}
        for v in range(n):
            shifted = (prev + V[v]) % det
            for row in shifted:
                acc[pack(row)] = row
        S[d] = acc
        print(f"    |S_{d}| = {len(S[d])}")
    assert len(S[dmax]) == det, "effective classes do not cover Jac"
    # rank DP: r(x, d) = 1 + min_v r(x - [(v)-(q)], d-1)
    rank = [dict() for _ in range(dmax + 1)]
    rank[0] = {pack(zero): 0}
    for d in range(1, dmax + 1):
        rd = {}
        prev_rank = rank[d - 1]
        for kkey, karr in S[d].items():
            m = None
            for v in range(n):
                r = prev_rank.get(pack(karr - V[v]), -1)
                m = r if m is None else min(m, r)
                if m == -1:
                    break
            rd[kkey] = m + 1
        rank[d] = rd

    def r_of(karr, d):
        if d < 0 or d > dmax:
            return -1
        return rank[d].get(pack(karr), -1)

    all_keys = list(S[dmax].values())
    pairs = 0
    for d in range(dmin, dmax + 1):
        dk = 2 * g - 2 - d
        for x in all_keys:
            lhs = r_of(x, d) - r_of((kK - x) % det, dk)
            assert lhs == d - g + 1, (name, d, lhs)
            pairs += 1
    print(f"    Riemann-Roch verified on all {pairs:,} (class, degree)")
    print(f"    pairs, degrees {dmin}..{dmax}")
    rK = r_of(kK, 2 * g - 2)
    print(f"    r(K) = {rK} by the sumset route")
    assert rK == g - 1
    maxr = [max(rank[d].values()) if rank[d] else -1
            for d in range(dmax + 1)]
    gon = min(d for d in range(dmax + 1) if maxr[d] >= 1)
    print(f"    max rank by degree 0..{dmax}: {maxr}; gonality {gon}")
    return {"det": det, "S": S, "rank": rank, "r_of": r_of, "kK": kK,
            "V": V, "pack": pack, "max_rank_by_degree": maxr,
            "gonality": gon, "pairs": pairs, "rK": rK}


ss4 = ss_exhaustive("quartic skeleton", len(core4), edges4, K4, -1, 5)
assert ss4["pairs"] == 1372 and ss4["rK"] == 2
assert ss4["max_rank_by_degree"] == [0, 0, 0, 1, 2, 2]
assert ss4["gonality"] == 3
ss5 = ss_exhaustive("quintic skeleton", len(core5), edges5, K5, -1, 11)
assert ss5["pairs"] == 437060 and ss5["rK"] == 5
assert ss5["max_rank_by_degree"] == [0, 0, 0, 0, 1, 2, 2, 2, 3, 4, 5, 5]
assert ss5["gonality"] == 4
print("  exhaustive Riemann-Roch: 1,372 quartic + 437,060 quintic pairs;")
print("  r(K) = 2 (quartic) and r(K) = 5 (quintic), by the sumset route")

# Duet's optional item: the unique degree-5 class H with r(H) = 2.
ss_rank5, ss_S5 = ss5["rank"], ss5["S"]
ss_pack5, ss_det5 = ss5["pack"], ss5["det"]
ss_deg5_r2 = [k for k, r in ss_rank5[5].items() if r == 2]
assert len(ss_deg5_r2) == 1
ss_H = ss_S5[5][ss_deg5_r2[0]]
assert ss_pack5((2 * ss_H) % ss_det5) == ss_pack5(ss5["kK"]), "2H is not K"
ss_r1_deg4 = {k for k, r in ss_rank5[4].items() if r == 1}
ss_HmV = {ss_pack5((ss_H - ss5["V"][v]) % ss_det5)
          for v in range(len(core5))}
assert ss_r1_deg4 == ss_HmV and len(ss_r1_deg4) == 22
print("  unique degree-5 class H with r(H) = 2, and 2H ~ K; the 22")
print("  degree-4 rank-1 classes are exactly H - (v), one per vertex")

summary["sumset"] = {
    "quartic_pairs": ss4["pairs"], "quintic_pairs": ss5["pairs"],
    "rK_quartic": ss4["rK"], "rK_quintic": ss5["rK"],
    "gonality_quartic": ss4["gonality"],
    "gonality_quintic": ss5["gonality"],
    "max_rank_by_degree_quartic": ss4["max_rank_by_degree"],
    "max_rank_by_degree_quintic": ss5["max_rank_by_degree"],
    "H": {"degree": 5, "rank": 2, "unique": True, "two_H_is_K": True,
          "degree4_rank1_classes": len(ss_r1_deg4),
          "degree4_rank1_are_H_minus_vertex": True},
    "rK_long_pole": "direct enumeration 227.8 s clean process, cache "
                    "80732 -- Phase 2 evidence, documented in the "
                    "header, NOT re-run in this bundle",
}
summary["timing"] = {
    "n13_subsets": 4095,
    "drawn_day20_originals_ms": {
        "brute_reduced_n13": 2.541, "dhar_reduced_n13": 0.062,
        "brute_effective_n13": 0.005, "dhar_effective_n13": 0.015,
        "dhar_n22": 0.022},
    "phase2_remeasured_ms": {
        "brute_reduced_n13": 2.5504271189371743,
        "dhar_reduced_n13": 0.060105323791503906,
        "brute_effective_n13": 0.005380312601725261,
        "dhar_effective_n13": 0.014801820119222006,
        "dhar_n22": 0.021723906199137367},
    "note": "Phase 2 re-measurement (ch17-phase2-timing.json) confirmed "
            "the Day 20 originals; the values drawn in the chapter are "
            "the Day 20 originals.",
}

with open(os.path.join(HERE, "ch17_summary.json"), "w") as fh:
    json.dump(summary, fh, indent=1)
print("ALL CHAPTER-17 PHASE-3 BUNDLE ASSERTIONS PASSED")
