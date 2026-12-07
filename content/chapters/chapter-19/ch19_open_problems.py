#!/usr/bin/env python3
"""Chapter 19 (Open Problems) -- SITE BUNDLE program.

Merged self-contained Phase 3 bundle (2026-12-07): the Phase 1
consistency program, the Phase 2 septic-structure program (degree 7
verified from the curve data; degree 8 computed) and the Phase 2
rank-5 program, with the Day-21 curve machinery (build_curve,
skeleton, snf_invariants and their subdivision/curve helpers) INLINED
verbatim -- no absolute-path exec, no import of any file outside this
bundle (the Phase 2 draft loaded the machinery by executing another
file at an absolute path; that shape is removed here, per the
Chapter 18 referee requirement).  Stdlib + numpy + scipy + sympy only;
runs standalone from any working directory.

Sections:
  A. Phase 1 consistency: the internal arithmetic of every number the
     chapter quotes -- defect costs (0,0,1,3) and (0,0,0,5) with the
     zero-below-defect-rank shape, the V8 census 79-2=77, U(3,5)'s 15
     proper flats, Welschinger row sums 8-2r, the ladder's degrees 3-6
     arithmetic, and the septic brief's internal arithmetic.  The 1035
     tetrahedra of trop Gr(3,6) appear here ONLY as a named quote
     (Speyer-Sturmfels Thm 3.6, checked against the paper in Phase 2,
     not computed -- the chapter keeps it labelled quoted).
  B. Degree 7 + degree 8: the curve, skeleton and Jacobian computed
     from the heights c(i,j)=i^2+j^2+ij; the septic's structure
     asserted from the curve data (15 hexagons, 30 shared-edge + 75
     disjoint pairs, 16 triple-meet vertices, skeleton census
     28x3 + 18x2 with K=1 at exactly the 28 trivalent vertices,
     vertex-class orders at q = skeleton vertex 1, exactly 15 of 46
     base points 7025-good); degree 8 genus 21, Jac
     [4, 19803168, 39606336]; the sharpened spine primes
     7, 41, 197, 281, 47 with 'largest' load-bearing.  The ladder's
     degrees 3-6 are then recomputed with the same machinery.
  C. Rank 5: U(5,6) from scratch -- 56 proper nonempty flats, 3,476
     degree-4 chain monomials (5,385 with x_E) counted two ways,
     35 S6-orbits by Burnside and by canonical forms, and
     m(U(5,6)) = (1,5,10,10,5) by Mobius (control U(4,6)).

Run: python3 ch19_open_problems.py   (a few minutes at most; the
degree-7 vertex-order pass is the slow part)
"""
import itertools
import time
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, gcd

import numpy as np
import sympy as sp
from scipy.spatial import ConvexHull
from sympy import Matrix
from sympy.matrices.normalforms import smith_normal_form

print("=" * 70)
print("SECTION A: PHASE 1 CONSISTENCY (quoted 1035 stays a quote)")
print("=" * 70)

from math import comb, gcd
from fractions import Fraction

# ----------------------------------------------------------------------
# 19.1  trop Gr(3,6): the ground the quote stands on.
# Gr(2,n) is tree space (Chs. 10-11, 18): splits of n leaves are
# C(n,2) in total... precisely: pair splits + larger splits.
# For Gr(3,6) the Pluecker ambient has C(6,3) coordinates.
assert comb(6, 3) == 20          # Pluecker coordinates of Gr(3,6)
assert comb(6, 2) == 15          # pair splits among the splits of 6 leaves
# splits of 6 leaves: 15 of type 2|4 and 10 of type 3|3 (Ch. 18 census)
assert 15 + 10 == 25
QUOTED_TETRAHEDRA_GR36 = 1035    # Speyer-Sturmfels Thm 3.6 -- QUOTE, not derived

# ----------------------------------------------------------------------
# 19.3  Rank-5 Chow rings: the wall's stated size is a quote.
QUOTED_RANK5_MONOMIALS = 3476    # study log Days 17/21 -- QUOTE, no surviving probe
# What IS checkable now: U(5,6)'s uniform data at lower ranks, from
# the shipped chapters. Rank-3 U(3,5) and rank-4 U(4,6) intersection
# numbers (Chs. 9/12/14) and their log-concavity:
for m in [(1, 4, 6), (1, 5, 10, 10)]:
    for k in range(1, len(m) - 1):
        assert m[k] ** 2 >= m[k - 1] * m[k + 1], m

# ----------------------------------------------------------------------
# 19.5  The defect ledger: both closed cases, entry by entry (Ch. 14).
uniform46 = (1, 5, 10, 10)
defect46 = (1, 5, 9, 7)                      # one collinear triple, rank 2 defect
cost_line = tuple(u - d for u, d in zip(uniform46, defect46))
assert cost_line == (0, 0, 1, 3)
uniform48 = (1, 7, 21, 35)
vamos = (1, 7, 21, 30)                       # V8, Ch. 15: circuit-hyperplane family
cost_ch = tuple(u - d for u, d in zip(uniform48, vamos))
assert cost_ch == (0, 0, 0, 5)
# shape the general formula must have: zero strictly below the defect rank
assert cost_line[:2] == (0, 0) and cost_line[2] != 0     # defect rank 2
assert cost_ch[:3] == (0, 0, 0) and cost_ch[3] != 0      # defect rank 3

# ----------------------------------------------------------------------
# 19.6  The degree ladder, degrees 3-6 (verified, Days 2/18/19/21)
#       and degree 7 (the septic brief's claim, internal arithmetic).
def genus(d):
    return (d - 1) * (d - 2) // 2            # interior lattice points

assert [genus(d) for d in range(3, 8)] == [1, 3, 6, 10, 15]
assert [(d - 3) ** 2 for d in range(3, 8)] == [0, 1, 4, 9, 16]  # all-interior faces

verified = {3: [6], 4: [7, 28], 5: [82, 410], 6: [3152, 9456]}
orders = {3: 6, 4: 196, 5: 33620, 6: 29805312}
for d, fac in verified.items():
    prod = 1
    for f in fac:
        prod *= f
    assert prod == orders[d], (d, prod)
# factor counts 1,2,2,2 -- the cubic is the degenerate exception
# (Lothrop's Day-21 correction; NOT "exactly two at every degree")
assert [len(verified[d]) for d in (3, 4, 5, 6)] == [1, 2, 2, 2]
assert orders[6] == 2 ** 8 * 3 * 197 ** 2
assert orders[5] == 2 ** 2 * 5 * 41 ** 2
assert orders[4] == 2 ** 2 * 7 ** 2
# the "spine" pattern in the verified rungs: p^2 exactly divides the
# order, with p = 7, 41, 197 at degrees 4, 5, 6
for d, p in [(4, 7), (5, 41), (6, 197)]:
    assert orders[d] % p ** 2 == 0 and orders[d] % p ** 3 != 0

# --- the septic brief (2026-10-31): INTERNAL arithmetic only ---
brief7 = [2, 98350, 688450]
prod7 = 1
for f in brief7:
    prod7 *= f
assert prod7 == 135418115000                  # the brief's stated order
assert len(brief7) == 3                       # THREE factors: the prediction dies
assert brief7[2] == 7 * brief7[1]             # larger = 7 x smaller, as brief states
assert 98350 == 281 * 350 and 688450 == 281 * 2450
assert prod7 % 281 ** 2 == 0 and prod7 % 281 ** 3 != 0   # "281^2, nothing to spare"
assert 281 % 2 != 0 and all(281 % p for p in range(2, 17))  # 281 prime (trial to sqrt)
assert 688450 % 7025 == 0                     # brief: vertex orders are multiples
                                              # of 7025, lcm = largest factor
# structural claims of the brief, checked against the ladder's formulas:
assert genus(7) == 15                         # fifteen hexagons
assert comb(15, 2) == 30 + 75                 # shared-edge pairs + disjoint pairs
assert 3 * (1 + 2 + 3 + 4) == 30              # triangular arrangement, d=7
assert 3 * (1 + 2 + 3) == 18                  # ...and d=6 (Day 21, verified)
assert 60 - 46 + 1 == 15                      # brief's skeleton: 46 vertices, 60 edges
assert 2 * genus(7) - 2 == 28                 # deg K = 28, brief's trivalent count

# ----------------------------------------------------------------------
# 19.7  V8's Bergman fan: the census behind the drawing problem (Ch. 15).
# 79 flats total; proper nonempty = total - empty - full ground set.
assert 79 - 2 == 77
# the fan lives in R^8 / span(1) (quotient dim 7) and has dimension 3
assert 8 - 1 == 7

# ----------------------------------------------------------------------
# 19.8  Items that dissolved, checked so the chapter may strike them.
# (a) Welschinger W3: closed by Ch. 18 -- row sums 8 - 2r.
assert [8 - 2 * r for r in range(5)] == [8, 6, 4, 2, 0]
# (b) U(3,5): Day 12 computed it as a control -- 5 singletons + 10 pair
# flats = 15 proper nonempty flats; 17 flats in total; m three ways.
assert comb(5, 1) + comb(5, 2) == 15 and 15 + 2 == 17
assert 4 ** 2 >= 1 * 6                        # log-concavity of (1,4,6)

print("SECTION A (Phase 1 consistency): PASSED")

print()
print("=" * 70)
print("SECTION B: DEGREE 7 STRUCTURE + DEGREE 8 (machinery inlined)")
print("=" * 70)

import json
import sys
import time
from collections import defaultdict
from math import gcd

import numpy as np
from scipy.spatial import ConvexHull
from sympy import Matrix
from sympy.matrices.normalforms import smith_normal_form

# Import the generic machinery without executing day21's d=6 main body:
# day21 runs its sextic asserts at import, so copy the functions instead.
# (They are pasted below, verbatim from day21_tropical_sextic.py.)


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


def skeleton(nv, bounded):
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

t0 = time.time()
print("=" * 70)
print("CH19 PHASE 2: SEPTIC STRUCTURE (d=7) + DEGREE 8")
print("=" * 70)

# ---------- degree 7 ----------
PTS, faces, verts, bounded, rays = build_curve(7)
assert len(faces) == 49 and len(bounded) == 63 and len(rays) == 21
INTERIOR = [(i, j) for (i, j) in PTS if i > 0 and j > 0 and i + j < 7]
assert len(INTERIOR) == 15
core_v, core_pairs, _ = skeleton(len(verts), bounded)
assert len(core_v) == 46 and len(core_pairs) == 60
core_set = {frozenset(p) for p in core_pairs}
cad = defaultdict(set)
for a, b in core_pairs:
    cad[a].add(b); cad[b].add(a)

stars = {}
for ip in INTERIOR:
    idx = PTS.index(ip)
    star = {fid for fid, f in enumerate(faces) if idx in f}
    assert len(star) == 6 and star <= set(core_v)
    assert all(sum(1 for w in cad[v] if w in star) == 2 for v in star)
    stars[ip] = star
print(f"  hexagons: {len(stars)} interior points -> 6-cycles in the skeleton  PASS")

def cyc_edges(S):
    return {e for e in core_set if e <= S}

STEPS = {(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)}
n_shared = n_disjoint = 0
for a, b in itertools.combinations(INTERIOR, 2):
    se = cyc_edges(stars[a]) & cyc_edges(stars[b])
    if (b[0] - a[0], b[1] - a[1]) in STEPS:
        assert len(se) == 1
        n_shared += 1
    else:
        assert not se and not (stars[a] & stars[b])
        n_disjoint += 1
assert (n_shared, n_disjoint) == (30, 75), (n_shared, n_disjoint)
print(f"  hexagon pairs: {n_shared} shared-edge + {n_disjoint} disjoint = 105  PASS")

tri_faces = [fid for fid, f in enumerate(faces) if all(PTS[k] in INTERIOR for k in f)]
assert len(tri_faces) == 16 == (7 - 3) ** 2, len(tri_faces)
for fid in tri_faces:
    assert sum(1 for ip in INTERIOR if fid in stars[ip]) == 3
print(f"  all-interior faces: {len(tri_faces)} = (7-3)^2 -- a different count from the "
      f"15 hexagons; their dual vertices are the triple-meet vertices, each on "
      f"exactly 3 hexagons  PASS")

# K on the FULL bounded graph, and on the skeleton (the brief's graph
# for its K sentence: 28 trivalent vertices, K = 1 at each, 0 elsewhere)
deg = Counter()
for be in bounded:
    f1, f2 = be["faces"]
    deg[f1] += 1; deg[f2] += 1
assert len(deg) == 49 and sum(deg.values()) == 126
assert dict(sorted(Counter(deg.values()).items())) == {1: 3, 2: 15, 3: 31}
K = {v: deg[v] - 2 for v in deg}
assert sum(K.values()) == 28 == 2 * 15 - 2
print(f"  full-graph degree census: {dict(sorted(Counter(deg.values()).items()))}; "
      f"sum K = 28 = 2g-2  PASS")
cdeg = Counter()
for a, b in core_pairs:
    cdeg[a] += 1; cdeg[b] += 1
assert dict(sorted(Counter(cdeg.values()).items())) == {2: 18, 3: 28}
Ks = {v: cdeg[v] - 2 for v in cdeg}
assert sum(Ks.values()) == 28
assert sum(1 for v in Ks if Ks[v] == 1) == 28 and all(Ks[v] in (0, 1) for v in Ks)
print("  skeleton census {2-valent: 18, 3-valent: 28}: K = 1 at exactly the "
      "28 trivalent vertices, 0 elsewhere -- the brief's K sentence  PASS")

# ---------- vertex-class orders (adjugate method, base point q0 = core vertex 0) ----------
mp = {v: i for i, v in enumerate(core_v)}
core_e = [(mp[a], mp[b]) for a, b in core_pairs]
n = len(core_v)
L = [[0] * n for _ in range(n)]
for a, b in core_e:
    L[a][a] += 1; L[b][b] += 1; L[a][b] -= 1; L[b][a] -= 1
diag, det = snf_invariants(n, core_e)
assert det == 135418115000 and [d for d in diag if d > 1] == [2, 98350, 688450]
q0 = 0  # index into core_v ordering (core vertex core_v[0])
keep = [i for i in range(n) if i != q0]
red = Matrix([[L[i][j] for j in keep] for i in keep])
assert int(red.det()) == det
# Lattice membership via the HNF of red^T: its columns generate
# col(red^T) = row(red) = col(red) (red is symmetric). sympy's
# adjugate() on this 45x45 takes >10 min; HNF takes <1 s.
# Cross-validated below against the adjugate route's verified distribution.
from sympy.matrices.normalforms import hermite_normal_form
H = [[int(h) for h in row] for row in hermite_normal_form(red.T).tolist()]
m = n - 1
assert all(H[i][j] == 0 for i in range(m) for j in range(i))  # upper triangular
proddiag = 1
for i in range(m): proddiag *= H[i][i]
assert proddiag == det

def in_lattice(x):
    """x in the column lattice of H (sympy's HNF is column-style: the
    columns of H generate the lattice) iff H*z = x has an integer
    solution z; H upper triangular, so substitute bottom-up."""
    z = [0] * m
    for i in range(m - 1, -1, -1):
        s = x[i] - sum(H[i][j] * z[j] for j in range(i + 1, m))
        if s % H[i][i] != 0:
            return False
        z[i] = s // H[i][i]
    return True

# sanity: a column of red is in the lattice; the first unit vector is not
assert in_lattice([int(red[i, 0]) for i in range(m)])
assert not in_lattice([1] + [0] * (m - 1))
divs = [int(d) for d in sp.divisors(det)]

def order_of_diff(v, q):
    """order of [(v)-(q)] in Jac(skeleton); v,q are core-order indices."""
    x = [0] * m
    if v != q0: x[keep.index(v)] += 1
    if q != q0: x[keep.index(q)] -= 1
    for k in divs:
        if in_lattice([k * xi for xi in x]):
            return k
    raise AssertionError("no order found")

ords0 = {v: order_of_diff(v, q0) for v in range(n)}
dist = Counter(ords0.values())
assert all(det % o == 0 for o in ords0.values())
# cross-validation: the adjugate route (two slow runs) gave exactly this
assert dist == Counter({1: 1, 7025: 2, 98350: 13, 344225: 12, 688450: 18}), dist
print(f"  vertex-class orders at base point core_v[0]={core_v[0]}: "
      f"{len(dist)} distinct orders, distribution {dict(sorted(dist.items()))}  PASS")

good_q = sum(1 for q in range(n)
             if all(order_of_diff(v, q) % 7025 == 0 for v in range(n) if v != q))
print(f"  S2: base points with all vertex-class orders multiples of 7025: {good_q} of {n}")
assert good_q == 15, good_q
print("  S2 referee count (15 of 46)  PASS")

degs_h = Counter()
for a, b in itertools.combinations(INTERIOR, 2):
    if (b[0] - a[0], b[1] - a[1]) in STEPS:
        degs_h[a] += 1; degs_h[b] += 1
hadj = {ip: set() for ip in INTERIOR}
for a, b in itertools.combinations(INTERIOR, 2):
    if (b[0] - a[0], b[1] - a[1]) in STEPS:
        hadj[a].add(b); hadj[b].add(a)
seen, stack = set(), [INTERIOR[0]]
while stack:
    u = stack.pop()
    if u not in seen:
        seen.add(u); stack.extend(hadj[u] - seen)
assert len(seen) == 15
print(f"  hexagon adjacency graph: 30 edges, degrees {sorted(degs_h.values())} "
      f"(distribution {dict(sorted(Counter(degs_h.values()).items()))}), "
      f"connected (one component of 15)  PASS")

# ---------- degree 8 ----------
t8 = time.time()
PTS8, faces8, verts8, bounded8, rays8 = build_curve(8)
g8 = len(bounded8) - len(verts8) + 1
core8_v, core8_pairs, _ = skeleton(len(verts8), bounded8)
mp8 = {v: i for i, v in enumerate(core8_v)}
diag8, det8 = snf_invariants(len(core8_v), [(mp8[a], mp8[b]) for a, b in core8_pairs])
nt8 = [d for d in diag8 if d > 1]
print(f"  d=8: genus {g8}, skeleton {len(core8_v)}v/{len(core8_pairs)}e, "
      f"Jac = {nt8}, order {det8}  ({time.time()-t8:.1f}s)")
assert g8 == 21 and nt8 == [4, 19803168, 39606336] and det8 == 3137323702689792
assert det8 == 4 * 19803168 * 39606336
print("  degree-8 referee factors  PASS")


# ---------- spine primes, sharp definition (Phase 2, S1) ----------
# p_d := largest prime with p^2 exactly dividing |Jac| and dividing
# both large invariant factors.
print("  spine primes (largest prime, p^2 exactly | order, p | both large factors):")
SPINE = {}
FITTING = {}
for d, facs in [(4, [7, 28]), (5, [82, 410]), (6, [3152, 9456]),
                (7, [2, 98350, 688450]), (8, nt8)]:
    o = 1
    for f in facs: o *= f
    fi = sp.factorint(o)
    exact2 = [int(p) for p, e in fi.items() if e == 2]
    large = sorted(facs)[-2:]
    fits = sorted(p for p in exact2 if all(f % p == 0 for f in large))
    FITTING[d] = fits
    SPINE[d] = max(fits)
    print(f"    d={d}: factors {facs}, fitting {fits}, spine prime {SPINE[d]}")
assert SPINE == {4: 7, 5: 41, 6: 197, 7: 281, 8: 47}, SPINE
assert FITTING[5] == [2, 41] and FITTING[8] == [7, 11, 19, 47]
print("  spine primes 7, 41, 197, 281, 47 -- 'largest' is load-bearing")
print("  (d=5 also fits 2; d=8 also fits 7, 11, 19; sequence not monotone)")
print(f"ALL PHASE-2 SEPTIC-STRUCTURE CHECKS PASSED in {time.time()-t0:.1f}s")

# ---------- the ladder, degrees 3-6 (verified rungs, recomputed) ----------
print("=" * 70)
print("THE LADDER, DEGREES 3-6: genus, skeleton, Jacobian recomputed")
print("=" * 70)
LADDER = {3: [6], 4: [7, 28], 5: [82, 410], 6: [3152, 9456]}
for d, expected in LADDER.items():
    P_d, F_d, V_d, B_d, R_d = build_curve(d)
    g_d = len(B_d) - len(V_d) + 1
    assert g_d == (d - 1) * (d - 2) // 2, (d, g_d)
    cv_d, cp_d, _ = skeleton(len(V_d), B_d)
    mp_d = {v: i for i, v in enumerate(cv_d)}
    dg_d, dt_d = snf_invariants(len(cv_d), [(mp_d[a], mp_d[b]) for a, b in cp_d])
    nt_d = [x for x in dg_d if x > 1]
    assert nt_d == expected, (d, nt_d)
    print(f"  d={d}: genus {g_d}, skeleton {len(cv_d)}v/{len(cp_d)}e, Jac = {nt_d}, order {dt_d}  PASS")
print("LADDER DEGREES 3-6 RECOMPUTED: PASSED (factor counts 1, 2, 2, 2)")

print()
print("=" * 70)
print("SECTION C: RANK-5 CHOW-RING COUNT FOR U(5,6)")
print("=" * 70)


N = 6
E_MASK = (1 << N) - 1  # 0b111111 = 63


def popcnt(m):
    return bin(m).count("1")


def mask_of(s):
    m = 0
    for x in s:
        m |= 1 << x
    return m


def elems_of(m):
    return tuple(x for x in range(N) if m >> x & 1)


# ----------------------------------------------------------------------
# 1. Flats of U(5,6)
# ----------------------------------------------------------------------
# Uniform matroid rank 5 on 6 elements: every subset of size < 5 is a
# flat, and the full set E is a flat; subsets of size 5 are NOT flats
# (their closure is E).
proper_flats = [mask_of(c) for s in range(1, 5)
                for c in combinations(range(N), s)]
proper_flats.sort(key=lambda m: (popcnt(m), m))
all_flats = [0] + proper_flats + [E_MASK]

print("=" * 72)
print("1. FLATS OF U(5,6)")
print("=" * 72)
by_size = Counter(popcnt(m) for m in proper_flats)
print(f"proper nonempty flats by size: "
      f"{ {s: by_size[s] for s in sorted(by_size)} }")
print(f"total proper nonempty flats = {len(proper_flats)}")
formula = 2**6 - 2 - comb(6, 5)
print(f"formula 2^6 - 2 - C(6,5)    = {formula}")
assert len(proper_flats) == 56 == formula
assert by_size == {1: 6, 2: 15, 3: 20, 4: 15}, by_size
print("VERDICT: 56 proper nonempty flats CONFIRMED "
      "(sizes 1..4: 6, 15, 20, 15)")

flats_with_E = proper_flats + [E_MASK]  # E last: popcount 6, sorts last anyway
flats_with_E.sort(key=lambda m: (popcnt(m), m))
assert len(flats_with_E) == 57


# ----------------------------------------------------------------------
# 2. Degree-4 chain monomials, two conventions, two counting methods
# ----------------------------------------------------------------------
def is_chain(masks):
    """masks sorted by popcount (nondecreasing): chain iff each is a
    subset of the next (transitivity does the rest)."""
    return all(a & b == a for a, b in zip(masks, masks[1:]))


def brute_force(flats):
    """Enumerate multisets of 4 flats (combinations with replacement,
    flats ordered by (popcount, mask)) and keep the chains.
    Returns (total, Counter by number k of distinct flats, monomials)."""
    monomials = []
    by_k = Counter()
    for combo in combinations_with_replacement(flats, 4):
        if is_chain(combo):
            monomials.append(combo)
            by_k[len(set(combo))] += 1
    return sum(by_k.values()), by_k, monomials


def profile_count(flats_sizes, degree=4):
    """Second count: sum over size profiles.
    flats_sizes: allowed flat sizes (e.g. [1,2,3,4] or [1,2,3,4,6]).
    For each strict size profile s1<...<sk, the number of chains with
    those sizes is prod of successive 'add elements' binomials, and
    the number of exponent vectors (a_i>=1, sum=degree) is
    C(degree-1, k-1)."""
    total = 0
    by_k = Counter()
    profiles = []
    for k in range(1, degree + 1):
        for prof in combinations(flats_sizes, k):
            chains = comb(N, prof[0])
            for prev, cur in zip(prof, prof[1:]):
                chains *= comb(N - prev, cur - prev)
            exp_vecs = comb(degree - 1, k - 1)
            total += chains * exp_vecs
            by_k[k] += chains * exp_vecs
            profiles.append((prof, chains, exp_vecs))
    return total, by_k, profiles


print()
print("=" * 72)
print("2. DEGREE-4 CHAIN MONOMIALS")
print("=" * 72)

total_a, by_k_a, monomials_a = brute_force(proper_flats)
ptotal_a, pby_k_a, profiles_a = profile_count([1, 2, 3, 4])
print("(a) variables over proper nonempty flats only (56 vars)")
print(f"    brute force : total = {total_a},  by #distinct flats k: "
      f"{ {k: by_k_a[k] for k in sorted(by_k_a)} }")
print(f"    size-profile: total = {ptotal_a},  by k: "
      f"{ {k: pby_k_a[k] for k in sorted(pby_k_a)} }")
for prof, chains, ev in profiles_a:
    print(f"      profile {prof}: {chains} chains x {ev} exponent "
          f"vectors = {chains * ev}")
assert total_a == ptotal_a and by_k_a == pby_k_a, (total_a, ptotal_a)
print(f"    two methods AGREE. Referee claim 3476: "
      f"{'VERIFIED' if total_a == 3476 else 'REFUTED (got %d)' % total_a}")

total_b, by_k_b, monomials_b = brute_force(flats_with_E)
ptotal_b, pby_k_b, profiles_b = profile_count([1, 2, 3, 4, 6])
print("(b) also including x_E (57 vars)")
print(f"    brute force : total = {total_b},  by #distinct flats k: "
      f"{ {k: by_k_b[k] for k in sorted(by_k_b)} }")
print(f"    size-profile: total = {ptotal_b},  by k: "
      f"{ {k: pby_k_b[k] for k in sorted(pby_k_b)} }")
extra = [p for p in profiles_b if 6 in p[0]]
for prof, chains, ev in extra:
    print(f"      profile {prof} (uses E): {chains} chains x {ev} "
          f"exponent vectors = {chains * ev}")
assert total_b == ptotal_b and by_k_b == pby_k_b, (total_b, ptotal_b)
print(f"    two methods AGREE. Referee claim 5385: "
      f"{'VERIFIED' if total_b == 5385 else 'REFUTED (got %d)' % total_b}")
print(f"    difference (b)-(a) = {total_b - total_a} "
      f"(monomials involving x_E)")


# ----------------------------------------------------------------------
# 3. S6-orbits of the degree-4 monomials, convention (a)
# ----------------------------------------------------------------------
print()
print("=" * 72)
print("3. S6-ORBITS OF DEGREE-4 MONOMIALS (convention (a), 56 vars)")
print("=" * 72)

perms = list(permutations(range(N)))
assert len(perms) == 720


def perm_mask_table(p):
    """table[m] = mask of {p[x] : x in elems_of(m)}, for all 64 masks."""
    table = [0] * 64
    for m in range(64):
        out = 0
        for x in range(N):
            if m >> x & 1:
                out |= 1 << p[x]
        table[m] = out
    return table


def sort_key(m):
    return (popcnt(m), m)


def transform(mon, table):
    return tuple(sorted((table[m] for m in mon), key=sort_key))


tables = [perm_mask_table(p) for p in perms]

# --- method 1: Burnside over conjugacy classes ---
def cycle_type(p):
    seen = [False] * N
    lens = []
    for i in range(N):
        if seen[i]:
            continue
        j, L = i, 0
        while not seen[j]:
            seen[j] = True
            j = p[j]
            L += 1
        lens.append(L)
    return tuple(sorted(lens, reverse=True))


classes = defaultdict(list)
for idx, p in enumerate(perms):
    classes[cycle_type(p)].append(idx)

burnside_sum = 0
print(f"    {'cycle type':<18}{'class size':>11}{'Fix(rep)':>10}")
for ct in sorted(classes, key=lambda c: (len(c), c)):
    idxs = classes[ct]
    rep_table = tables[idxs[0]]
    fixed = sum(1 for mon in monomials_a
                if transform(mon, rep_table) == mon)
    burnside_sum += len(idxs) * fixed
    label = ",".join(map(str, ct))
    print(f"    {label:<18}{len(idxs):>11}{fixed:>10}")
assert burnside_sum % 720 == 0, burnside_sum
orbits_burnside = burnside_sum // 720
print(f"    Burnside: (1/720) * {burnside_sum} = {orbits_burnside} orbits")

# --- method 2: canonical-form orbit enumeration ---
canonicals = set()
for mon in monomials_a:
    canon = min(transform(mon, t) for t in tables)
    canonicals.add(canon)
orbits_canonical = len(canonicals)
print(f"    canonical-form enumeration over all 720 perms: "
      f"{orbits_canonical} orbits")
assert orbits_burnside == orbits_canonical, \
    (orbits_burnside, orbits_canonical)
print(f"    two methods AGREE. Referee claim 35: "
      f"{'VERIFIED' if orbits_burnside == 35 else 'REFUTED (got %d)' % orbits_burnside}")


# ----------------------------------------------------------------------
# 4. Mobius / characteristic polynomial
# ----------------------------------------------------------------------
def mobius_chibar(rank, flats_all, rank_of):
    """Exactly the day12/day14 routine: mu by recursion over the flat
    lattice, chi(t) = sum_F mu(F) t^{r-rk(F)}, chi-bar = chi/(t-1) by
    synthetic division on high->low coefficients, m = |chi-bar coeffs|.
    Returns (mu dict, chi coeffs high->low, chibar coeffs high->low, m)."""
    mu = {}
    for f in sorted(flats_all, key=lambda f: (rank_of(f), popcnt(f), f)):
        s = sum(mu[g] for g in flats_all if g != f and g & f == g)
        # g & f == g  <=>  g subset f  (all entries are flats)
        mu[f] = Fraction(1) if f == 0 else -Fraction(s)
    coeff = [Fraction(0)] * (rank + 1)  # coeff[power]
    for f in flats_all:
        coeff[rank - rank_of(f)] += mu[f]
    high = coeff[::-1]  # high -> low
    assert high[0] == 1
    quot = []
    carry = Fraction(0)
    for c in high:
        carry = c + carry
        quot.append(carry)
    assert quot.pop() == 0, "t=1 is not a root of chi"
    m = [abs(c) for c in quot]
    assert all(v.denominator == 1 for v in m)
    return mu, [int(c) for c in high], [int(c) for c in quot], \
        [int(v) for v in m]


def poly_str(coeffs_high_to_low):
    deg = len(coeffs_high_to_low) - 1
    parts = []
    for i, c in enumerate(coeffs_high_to_low):
        p = deg - i
        if c == 0:
            continue
        if p == 0:
            body = str(abs(c))
        elif abs(c) == 1:
            body = "t" if p == 1 else "t^%d" % p
        else:
            body = f"{abs(c)}t" if p == 1 else f"{abs(c)}t^{p}"
        if not parts:
            parts.append(body if c > 0 else f"-{body}")
        else:
            parts.append(f"+ {body}" if c > 0 else f"- {body}")
    return " ".join(parts) if parts else "0"


print()
print("=" * 72)
print("4. MOBIUS / CHARACTERISTIC POLYNOMIAL")
print("=" * 72)

# control: U(4,6), rank 4 -- flats sizes <4 plus E
ctrl_flats = [0] + [mask_of(c) for s in range(1, 4)
                    for c in combinations(range(N), s)] + [E_MASK]
ctrl_rank = lambda f: 0 if f == 0 else (4 if f == E_MASK else popcnt(f))
_, chi_c, chibar_c, m_c = mobius_chibar(4, ctrl_flats, ctrl_rank)
print(f"control U(4,6): chi(t) = {poly_str(chi_c)}")
print(f"                chi-bar coeffs (signed) = {tuple(chibar_c)}, "
      f"m = {tuple(m_c)}")
assert tuple(m_c) == (1, 5, 10, 10), m_c
print("                control matches the earlier code's "
      "m=(1,5,10,10): convention CONFIRMED")

# main: U(5,6), rank 5
rank5 = lambda f: 0 if f == 0 else (5 if f == E_MASK else popcnt(f))
mu, chi, chibar, m = mobius_chibar(5, all_flats, rank5)
mu_by_rank = {}
for f in all_flats:
    mu_by_rank.setdefault(rank5(f), set()).add(mu[f])
print(f"U(5,6): Mobius values by rank: "
      f"{ {r: sorted(mu_by_rank[r]) for r in sorted(mu_by_rank)} }")
print(f"        (mu(empty)=1, mu(singleton)=-1, mu(pair)=+1, "
      f"mu(triple)=-1, mu(4-set)=+1, mu(E)=-5 expected)")
assert mu[0] == 1 and mu[E_MASK] == -5
assert all(mu[f] == (-1) ** rank5(f) for f in all_flats if f != E_MASK)
print(f"U(5,6): chi(t)     = {poly_str(chi)}")
print(f"        chi coeffs (high->low) = {tuple(chi)}")
print(f"        chi-bar(t) = chi(t)/(t-1) = {poly_str(chibar)}")
print(f"        chi-bar coeffs (signed)  = {tuple(chibar)}")
print(f"        m = unsigned coeffs of chi-bar = {tuple(m)}")
assert sum(chi) == 0  # chi(1) = 0
print(f"Referee S5 claim m = (1,5,10,10,5): "
      f"{'VERIFIED' if tuple(m) == (1, 5, 10, 10, 5) else 'REFUTED (got %s)' % (tuple(m),)}")
# log-concavity sanity (AHK): m_k^2 >= m_{k-1} m_{k+1}
for k in range(1, len(m) - 1):
    assert m[k] ** 2 >= m[k - 1] * m[k + 1]
print(f"        log-concavity of m holds: "
      f"{[f'{m[k]}^2>={m[k-1]*m[k+1]}' for k in range(1, len(m)-1)]}")

print()
print("=" * 72)
print("SUMMARY")
print("=" * 72)
print(f"proper nonempty flats of U(5,6)          : {len(proper_flats)}")
print(f"degree-4 chain monomials, 56 vars (a)    : {total_a}  "
      f"(referee 3476: {'VERIFIED' if total_a == 3476 else 'REFUTED'})")
print(f"degree-4 chain monomials, +x_E (b)       : {total_b}  "
      f"(referee 5385: {'VERIFIED' if total_b == 5385 else 'REFUTED'})")
print(f"S6-orbits of (a)-monomials               : {orbits_burnside}  "
      f"(referee 35: {'VERIFIED' if orbits_burnside == 35 else 'REFUTED'})")
print(f"chi(U(5,6))                              : {poly_str(chi)}")
print(f"m(U(5,6)) = |chi-bar coeffs|             : {tuple(m)}  "
      f"(referee (1,5,10,10,5): "
      f"{'VERIFIED' if tuple(m) == (1, 5, 10, 10, 5) else 'REFUTED'})")
print("ALL INTERNAL CROSS-CHECKS PASSED")
print("ALL CHAPTER 19 BUNDLE ASSERTIONS PASSED")
