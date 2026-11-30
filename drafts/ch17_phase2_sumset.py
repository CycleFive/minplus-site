#!/usr/bin/env python3
"""Chapter 17 Phase 2 -- R3 cross-check: Riemann-Roch by class sumsets.

Duet's R3 observation: the cache count 80,735 in Day 20's r(K) run is
C(27,5) + 5 = 80,730 + 5, where 80,730 = sum_{s=0}^{5} C(21+s, s) is
exactly the number of effective E of degree <= 5 the rank loop must
enumerate before it can finish -- so a second reducer producing the
same count corroborates nothing.  The independent route is:

  effective classes of degree d in Jac form the d-fold sumset of the
  vertex classes; rank is a class function, computed for EVERY class
  by the recursion r(x, d) = 1 + min_v r(x - [(v)-(q)], d-1)
  (r = -1 iff x is not an effective class of degree d);
  Riemann-Roch is then checked on every (class, degree) pair.

Classes are keyed by adj(L_red) * x mod det (injective on
Z^(n-1)/L Z^(n-1): adj = det * L^{-1}), packed as bytes.

Quintic: 33,620 classes x degrees -1..11 = 437,060 pairs (Duet's
number).  Quartic: 196 classes x degrees -1..5 = 1,372 pairs.
Also: Duet's optional item -- the degree-5 class H with r = 2,
2H ~ K, and the degree-4 rank-1 classes = H - (v).
"""
import itertools
import json
import os
import sys
from collections import Counter
from math import comb

import numpy as np
from sympy import Matrix

HERE = os.path.dirname(os.path.abspath(__file__))

assert comb(27, 5) == 80730 and sum(comb(21 + s, s) for s in range(6)) == 80730
print("R3 arithmetic: C(27,5) = 80,730 = sum_{s=0..5} C(21+s, s) = the "
      "number of E of degree <= 5 at n = 22; Day 20's 80,735 = that + 5 "
      "s=6 probes -- a loop-order artifact, not corroboration")

def load(name):
    s = json.load(open(os.path.join(HERE, name)))
    core = s["core_vertices"]
    mp = {v: i for i, v in enumerate(core)}
    edges = [(mp[a], mp[b]) for a, b in s["core_edges"]]
    return len(core), edges

def class_keys(n, edges):
    L = np.zeros((n, n), dtype=int)
    for a, b in edges:
        L[a, a] += 1; L[b, b] += 1; L[a, b] -= 1; L[b, a] -= 1
    keep = list(range(1, n))  # q = core index 0
    red = Matrix(L[np.ix_(keep, keep)].tolist())
    det = int(red.det())
    adj = np.array((red.inv() * det).tolist(), dtype=np.int64)
    assert all(int(x) == x for row in (red.inv() * det).tolist() for x in row)
    def key(vec):  # vec: degree-0 divisor on keep coords -> bytes key
        k = (adj @ np.asarray(vec, dtype=np.int64)) % det
        return k.astype("<u2").tobytes(), k
    return det, adj, key

def exhaustive(name, n, edges, K, dmin, dmax):
    det, adj, key = class_keys(n, edges)
    g = (int(K.sum()) + 2) // 2
    print(f"\n{name}: |Jac| = {det}, genus {g}, K deg {int(K.sum())}")
    keep = list(range(1, n))
    # vertex-difference keys V_v = key((v) - (q)) as int arrays
    V = []
    for v in range(n):
        vec = np.zeros(n - 1, dtype=np.int64)
        if v != 0:
            vec[v - 1] = 1
        _, k = key(vec)
        V.append(k)
    V = np.array(V)
    zero = np.zeros(n - 1, dtype=np.int64)
    # Class of a degree-d divisor D is the key of (D - d*(q)); subtracting
    # d*(q) changes only the q-coordinate, so on keep coords it is K[keep].
    _, kK = key(K[keep].astype(np.int64))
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
        print(f"  |S_{d}| = {len(S[d])}")
    assert len(S[dmax]) == det, "effective classes do not cover Jac"
    # rank DP: rank[d][key] for keys in S[d]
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
    # Riemann-Roch on every (class, degree) pair
    all_keys = list(S[dmax].values())
    pairs = 0
    for d in range(dmin, dmax + 1):
        dk = 2 * g - 2 - d
        for x in all_keys:
            lhs = r_of(x, d) - r_of((kK - x) % det, dk)
            assert lhs == d - g + 1, (d, lhs)
            pairs += 1
    print(f"  Riemann-Roch verified on all {pairs:,} (class, degree) pairs, "
          f"degrees {dmin}..{dmax}")
    rK = r_of(kK, 2 * g - 2)
    print(f"  r(K) = {rK} by the sumset route")
    assert rK == g - 1
    maxr = {}
    for d in range(0, dmax + 1):
        maxr[d] = max(rank[d].values()) if rank[d] else -1
    gon = min(d for d in range(dmax + 1) if maxr[d] >= 1)
    print(f"  max rank by degree 0..{dmax}: {[maxr[d] for d in range(dmax + 1)]}; "
          f"gonality {gon}")
    return det, S, rank, r_of, kK, V, pack, maxr, gon

# ---- quartic (degrees -1..5; 2g-2 = 4)
n4, e4 = load("day18_summary.json")
deg4 = [0] * n4
for a, b in e4:
    deg4[a] += 1; deg4[b] += 1
K4 = np.array([d - 2 for d in deg4])
exhaustive("quartic skeleton", n4, e4, K4, -1, 5)

# ---- quintic (degrees -1..11; 2g-2 = 10)
n5, e5 = load("day19_summary.json")
s20 = json.load(open(os.path.join(HERE, "day20_summary.json")))
K5 = np.array(s20["K_core"], dtype=np.int64)
det5, S5, rank5, r5, kK5, V5, pack5, maxr5, gon5 = exhaustive(
    "quintic skeleton", n5, e5, K5, -1, 11)

# ---- Duet's optional item: the hyperelliptic-like class H at degree 5
deg5s = [k for k, r in rank5[5].items() if r == 2]
print(f"\nOptional item: degree-5 classes with r = 2: {len(deg5s)}")
assert len(deg5s) == 1
H = S5[5][deg5s[0]]
assert pack5((2 * H) % det5) == pack5(kK5), "2H is not K"
print("  the unique such class H satisfies 2H ~ K (key equality)")
r1_deg4 = {k for k, r in rank5[4].items() if r == 1}
HmV = {pack5((H - V5[v]) % det5) for v in range(n5)}
print(f"  degree-4 classes with r = 1: {len(r1_deg4)}; "
      f"H - (v) over all v: {len(HmV)} distinct")
assert r1_deg4 == HmV and len(r1_deg4) == 22
print("  every degree-4 rank-1 class is H - (v) for a unique vertex v")

print("\nALL CHAPTER-17 PHASE-2 SUMSET ASSERTIONS PASSED (R3 + optional)")
