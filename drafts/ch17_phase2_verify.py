#!/usr/bin/env python3
"""Chapter 17 Phase 2 verification -- referee items R1, R2, S1, S2,
Try It 4, and the stall-vertex naming check.

Written 2026-11-30 for the Phase 2 session.  Imports the draft
chapter program's machinery by exec'ing its definitions only (the
draft program's own assertion body is NOT re-run here; it is re-run
separately as the Phase 2 chapter-program run).

Items:
  R1  q-dependence of the vertex-order histograms (every base point,
      both skeletons) + base-point-free all-pairs order counts.
  R2  audit of the original 490-divisor validation (how many were
      effective off q, i.e. how many got past the debt check), then a
      NON-vacuous validation: q-reduced divisors (brute force must
      scan every subset to answer True) and near-reduced divisors,
      Dhar test == subset test and fast reduce == BN reduce on all.
  S1  unit triangles of the subdivision have edge vectors exactly in
      {(1,0),(0,1),(1,-1)} up to sign -- the gluing rule's steps are
      the triangulation's own edges (duality, not discovery).
  S2  every skeleton edge has lattice length 1; the Euclidean lengths
      split 18 unit + 9 diagonal (quintic), 10 unit + 5 diagonal
      (quartic).
  Try It 4: lcm(1,2,5,41,82,410) = 410, forced by the 410 entry alone.
  Naming: q and the stall vertex named by face label AND dual
      triangle; core-index <-> face-label offset stated.
"""
import itertools
import json
import os
import random
import sys
from collections import Counter
from fractions import Fraction
from math import gcd

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from chip_firing import ChipFiring

# --- load the draft program's definitions without running its body ---
src = open(os.path.join(HERE, "ch17_chapter_program_draft.py")).read()
head = src.split("summary = {}")[0]
g = {"__file__": os.path.join(HERE, "ch17_chapter_program_draft.py")}
exec(compile(head, "ch17_chapter_program_draft.py (defs)", "exec"), g)
build_curve, skeleton = g["build_curve"], g["skeleton"]
lattice_aj, FastCF = g["lattice_aj"], g["FastCF"]
frac_inverse = g["frac_inverse"]

def lcm(a, b):
    return a * b // gcd(a, b)

# ================================================================ curves
pts4, faces4, verts4, bounded4, rays4 = build_curve(4)
core4, pairs4, _ = skeleton(bounded4)
mp4 = {v: i for i, v in enumerate(core4)}
edges4 = [(mp4[a], mp4[b]) for a, b in pairs4]
pts5, faces5, verts5, bounded5, rays5 = build_curve(5)
core5, pairs5, _ = skeleton(bounded5)
mp5 = {v: i for i, v in enumerate(core5)}
edges5 = [(mp5[a], mp5[b]) for a, b in pairs5]

s18 = json.load(open(os.path.join(HERE, "day18_summary.json")))
s19 = json.load(open(os.path.join(HERE, "day19_summary.json")))
assert core4 == s18["core_vertices"] and core5 == s19["core_vertices"]
print(f"core labels match Day 18/19 summaries")
print(f"  quartic core (face labels): {core4}")
print(f"  quintic core (face labels): {core5}")

def face_triangle(pts, faces, fid):
    return [tuple(pts[k]) for k in faces[fid]]

# ================================================================ naming
q4_face, q5_face = core4[0], core5[0]
print(f"\nNAMING: the draft program's q is core index 0 in both graphs:")
print(f"  quartic q = face {q4_face}, dual triangle {face_triangle(pts4, faces4, q4_face)}")
print(f"  quintic q = face {q5_face}, dual triangle {face_triangle(pts5, faces5, q5_face)}")
assert face_triangle(pts4, faces4, q4_face) == [(0, 3), (1, 2), (1, 3)]
assert face_triangle(pts5, faces5, q5_face) == [(3, 0), (3, 1), (4, 0)]

# stall vertex: replicate the draft program's choice
deg5 = [0] * len(core5)
for a, b in edges5:
    deg5[a] += 1; deg5[b] += 1
fast5 = FastCF(len(core5), edges5)
cands = [v for v in range(len(core5)) if v != 0 and deg5[v] == 2]
v_stall = max(cands, key=lambda v: fast5.dist[v])
print(f"  stall vertex = core index {v_stall} = face {core5[v_stall]}, "
      f"dual triangle {face_triangle(pts5, faces5, core5[v_stall])}, "
      f"distance {fast5.dist[v_stall]} from q, degree {deg5[v_stall]}")
assert v_stall == 6 and core5[v_stall] == 9
assert face_triangle(pts5, faces5, 9) == [(0, 4), (1, 3), (1, 4)]

# ================================================================ R1
print("\nR1: order histograms as a function of the base point q")
def hist_for_q(n, edges, q):
    return Counter(lattice_aj(n, edges, q=q).values())

for name, n, edges, draft_hist in (
        ("quartic", 13, edges4, Counter({7: 2, 14: 4, 28: 6})),
        ("quintic", 22, edges5, Counter({41: 2, 205: 3, 410: 16}))):
    hists = {}
    for q in range(n):
        hists[q] = hist_for_q(n, edges, q)
    match = [q for q, h in hists.items() if h == draft_hist]
    distinct = Counter(tuple(sorted(h.items())) for h in hists.values())
    print(f"  {name}: draft histogram {dict(sorted(draft_hist.items()))} "
          f"holds for q (core indices) {match} -- {len(match)} of {n}")
    for h, c in distinct.items():
        print(f"    histogram {dict(h)} : {c} base point(s)")
    if name == "quartic":
        assert len(match) == 3, match          # Duet R1: 3 of 13
    else:
        assert len(match) == 6, match          # Duet R1: 6 of 22
        other = Counter({41: 2, 82: 7, 205: 6, 410: 6})
        assert any(h == other for h in hists.values())

print("\nR1: base-point-free all-pairs order counts")
def all_pairs_hist(n, edges):
    """Orders of [(a)-(b)] over all unordered pairs, via the q=0
    lattice inverse (any fixed q represents every difference class)."""
    L = np.zeros((n, n), dtype=int)
    for a, b in edges:
        L[a, a] += 1; L[b, b] += 1; L[a, b] -= 1; L[b, a] -= 1
    keep = [v for v in range(n) if v != 0]
    pos = {v: i for i, v in enumerate(keep)}
    Lr = [[Fraction(int(L[i, j])) for j in keep] for i in keep]
    inv = frac_inverse(Lr)
    def order_of(vec):  # vec: dict vertex -> coeff, degree 0, vec[0] implied
        o = 1
        for r in range(n - 1):
            x = sum(c * inv[r][pos[v]] for v, c in vec.items() if v != 0)
            o = lcm(o, x.denominator)
        return o
    hist = Counter()
    for a, b in itertools.combinations(range(n), 2):
        vec = {a: 1, b: -1}
        hist[order_of(vec)] += 1
    return hist

ap4 = all_pairs_hist(13, edges4)
ap5 = all_pairs_hist(22, edges5)
print(f"  quartic all-pairs (78): {dict(sorted(ap4.items()))}")
print(f"  quintic all-pairs (231): {dict(sorted(ap5.items()))}")
assert ap4 == Counter({7: 15, 14: 21, 28: 42}), ap4      # Duet R1
assert ap5 == Counter({41: 24, 82: 33, 205: 36, 410: 138}), ap5
print("  both match Duet's R1 all-pairs counts exactly")

# S3 (part): lcm of the q=0 vertex orders is the exponent -- automatic
# because the vertex classes generate Jac; asserted here as a code
# check, and the draft text is corrected to call it one.
o5 = lattice_aj(22, edges5, q=0)
e = 1
for o in o5.values():
    e = lcm(e, o)
assert e == 410
print("\nS3: lcm of q=0 quintic vertex orders = 410 = largest SNF factor "
      "(automatic: vertex classes generate Jac -- a check, not evidence)")

# ================================================================ S1, S2
print("\nS1: subdivision edge vectors")
for d, pts, faces in ((4, pts4, faces4), (5, pts5, faces5)):
    steps = set()
    for f in faces:
        for i in range(3):
            a, b = pts[f[i]], pts[f[(i + 1) % 3]]
            steps.add((b[0] - a[0], b[1] - a[1]))
            steps.add((a[0] - b[0], a[1] - b[1]))
    assert steps == {(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)}, steps
    print(f"  d={d}: every unit triangle's edges are among "
          f"+/-(1,0), +/-(0,1), +/-(1,-1) -- the gluing steps are the "
          f"triangulation's own edge vectors")

print("\nS2: skeleton edge lengths")
for name, verts, bounded, pairs in (("quartic", verts4, bounded4, pairs4),
                                    ("quintic", verts5, bounded5, pairs5)):
    bmap = {tuple(sorted(be["faces"])): be for be in bounded}
    eu = Counter()
    tot = 0.0
    for a, b in pairs:
        be = bmap[(a, b)]
        seg = np.subtract(be["v2"], be["v1"])
        d = np.array(be["dir"], dtype=float)
        t = abs(float(np.dot(seg, d) / np.dot(d, d)))
        assert abs(t - 1.0) < 1e-9, (name, a, b, t)  # lattice length 1
        L = float(np.linalg.norm(seg))
        tot += L
        eu["unit" if abs(L - 1.0) < 1e-9 else "diag"] += 1
    print(f"  {name}: all {len(pairs)} skeleton edges have lattice length 1; "
          f"Euclidean split {dict(eu)}, total {tot:.4f}")
    if name == "quintic":
        assert eu == Counter({"unit": 18, "diag": 9}) and abs(tot - (18 + 9 * 2 ** 0.5)) < 1e-9
    else:
        assert eu == Counter({"unit": 10, "diag": 5}) and abs(tot - (10 + 5 * 2 ** 0.5)) < 1e-9

# ================================================================ Try It 4
dens = [1, 2, 5, 41, 82, 410]
o = 1
for x in dens:
    o = lcm(o, x)
assert o == 410 and all(410 % x == 0 for x in dens)
print("\nTry It 4 asserted: lcm(1,2,5,41,82,410) = 410; every other "
      "denominator already divides 410, so the 410 entry alone forces it")

# ================================================================ R2 audit
print("\nR2 audit: replaying the draft program's 490-divisor validation "
      "RNG stream")
rng1 = random.Random(1)
def replay(n, trials, lo=-2, hi=3):
    eff = 0
    degs = Counter()
    for _ in range(trials):
        D = [rng1.randint(lo, hi) for _ in range(n)]
        if all(D[v] >= 0 for v in range(n) if v != 0):
            eff += 1
        degs[sum(D)] += 1
    return eff, degs
pedges = [(i, j) for i, a in enumerate([set(s) for s in itertools.combinations(range(5), 2)])
          for j, b in enumerate([set(s) for s in itertools.combinations(range(5), 2)])
          if i < j and not (a & b)]
tot_eff = 0
for name, n, trials, kw in (("C6", 6, 200, {}), ("Petersen", 10, 150, {}),
                            ("quartic", 13, 100, {}),
                            ("quartic debt", 13, 40, {"lo": -6, "hi": 2})):
    eff, degs = replay(n, trials, **kw)
    tot_eff += eff
    print(f"  {name}: {eff}/{trials} effective off q "
          f"(degrees {min(degs)}..{max(degs)})")
print(f"  total effective off q: {tot_eff}/490")
assert tot_eff == 38, tot_eff   # Duet R2: only 38 get past the debt check
print("  Duet's count of 38 confirmed -- the other 452 exit at the debt "
      "check, where Dhar == subset is vacuous")

# ================================================================ R2 fix
print("\nR2 fix: validation on q-reduced and near-reduced divisors "
      "(the non-vacuous regime)")
rng2 = random.Random(20261130)
def validate_hard(name, n, edges, n_red=40, seed_note=""):
    cf = ChipFiring(n, edges, q=0)
    fast = FastCF(n, edges)
    cases = {"q-reduced (True)": [], "near-reduced": [], "effective random": []}
    seen = set()
    while len(cases["q-reduced (True)"]) < n_red:
        D = np.array([rng2.randint(-2, 3) for _ in range(n)])
        R = cf.reduced_class(D)
        t = tuple(int(x) for x in R)
        if t in seen:
            continue
        seen.add(t)
        assert all(R[v] >= 0 for v in range(n) if v != 0)
        cases["q-reduced (True)"].append(R)
        # near-reduced: one extra chip somewhere off q, or one removed
        v = rng2.randrange(1, n)
        Dp = R.copy(); Dp[v] += 1
        cases["near-reduced"].append(Dp)
        if R[v] > 0:
            Dm = R.copy(); Dm[v] -= 1
            cases["near-reduced"].append(Dm)
    for _ in range(40):
        D = np.zeros(n, dtype=int)
        D[0] = rng2.randint(-3, 0)
        for v in range(1, n):
            D[v] = rng2.randint(0, 2)
        cases["effective random"].append(D)
    total = true_ct = 0
    for kind, Ds in cases.items():
        t_ct = 0
        for D in Ds:
            a, b = fast.is_q_reduced(D), cf.is_q_reduced(D)
            assert a == b, (name, kind, D, a, b)
            assert np.array_equal(fast.reduce(D), cf.reduced_class(D)), (name, kind, D)
            t_ct += int(a); total += 1
        true_ct += t_ct
        print(f"  {name} / {kind}: {len(Ds)} divisors, {t_ct} q-reduced "
              f"-- Dhar == subset and fast reduce == BN on all")
    return total, true_ct

tot = tru = 0
for name, n, edges, nr in (("C6", 6, [(i, (i + 1) % 6) for i in range(6)], 40),
                           ("Petersen", 10, pedges, 40),
                           ("quartic skeleton", 13, edges4, 30)):
    a, b = validate_hard(name, n, edges, n_red=nr)
    tot += a; tru += b
print(f"  hard validation total: {tot} divisors, {tru} of them genuinely "
      f"q-reduced (full subset scans), the rest near-reduced/effective "
      f"with both True and False outcomes exercised")
assert tru >= 110

print("\nALL CHAPTER-17 PHASE-2 VERIFY ASSERTIONS PASSED (R1, R2, S1, S2, "
      "Try It 4, naming)")
