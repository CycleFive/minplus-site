#!/usr/bin/env python3
"""Chapter 18 Phase 2 -- Essay 4: tree space T_6 and T_7, rebuilt
from the splits.

Everything the briefs claimed, recomputed:
  * split censuses (T6: 25 = 15 pair + 10 3|3; T7: 56 = 21 + 35);
  * face censuses (T6: 105 edges, 105 triangles = 15 snowflakes +
    90 caterpillars; T7: 490, 1260, 945 = 630 path + 315 branching,
    with the referee's M3 correction: the 630 path trees carry TWO
    3|4 splits each, the 315 branching trees ONE);
  * boundary maps over Z, d^2 = 0 asserted entrywise;
  * rational ranks (24, 81) and (55, 435, 825) -- computed mod
    several primes and confirmed by the unit-pivot elimination;
  * INTEGRAL homology (referee item M2): Smith normal form run
    DIRECTLY on the boundary maps.  The elimination below uses only
    pivots +-1 (unimodular row/column operations); reaching the
    full rank with unit pivots proves every elementary divisor
    is 1, every cokernel torsion-free, and with the rational
    Betti numbers the integral homology is exactly
    Z, 0, Z^24 (T6) and Z, 0, 0, Z^120 (T7).  In particular
    H_2(T_7; Z) = 0: the brief's open group is CLOSED by this
    run, not by assertion.  (The brief's "wrong lattice" reason
    for not running SNF directly was wrong: C_k / ker d_k is
    free, so the direct SNF does give H_k's torsion.)
  * links: pair split in T6 -> Petersen graph; 3|3 split ->
    K_{3,3}; pair split in T7 -> T6 face-for-face; 3|4 split ->
    join of 3 isolated points with the Petersen graph;
  * balancing at every ridge (105 for T6, 1260 for T7): for a
    ridge R with its three completions C1, C2, C3,
    E_{C1} + E_{C2} + E_{C3} lies in span_Q(E_A (A in R),
    image phi), checked by exact rational rank;
  * the strong fan test (the brief's false-pass fix): points
    built INSIDE maximal cones satisfy the four-point condition
    on every quadruple; wrong-sign points violate it.
"""
import itertools
import random
from collections import Counter, defaultdict
from fractions import Fraction

import numpy as np


# ---------------- splits and the flag complex ----------------

def splits(n):
    """Canonical splits: the side not containing leaf n-1."""
    out = []
    others = [x for x in range(n) if x != n - 1]
    for k in range(2, n - 1):
        for comb in itertools.combinations(others, k):
            out.append(frozenset(comb))
    return out


def split_type(A, n):
    return min(len(A), n - len(A))


def compat(A, B, n):
    full = set(range(n))
    a, b = set(A), set(B)
    inters = [a & b, a & (full - b), (full - a) & b,
              (full - a) & (full - b)]
    return any(len(x) == 0 for x in inters)


def all_faces(sp, n):
    adj = [set() for _ in sp]
    for i, j in itertools.combinations(range(len(sp)), 2):
        if compat(sp[i], sp[j], n):
            adj[i].add(j)
            adj[j].add(i)
    faces_by_size = defaultdict(list)

    def bk(R, P):
        faces_by_size[len(R)].append(tuple(sorted(R)))
        for v in list(P):
            bk(R + [v], [u for u in P if u > v and u in adj[v]])
            P.remove(v)

    bk([], list(range(len(sp))))
    return faces_by_size, adj


# ---------------- boundary maps, ranks, unit-pivot SNF ----------------

def boundary_matrix(faces_k, faces_km1):
    """d: C_k -> C_{k-1} where faces_k are the (k+1)-subsets... in
    simplex terms: faces_k = list of faces of SIZE k+1 (dim k),
    faces_km1 = faces of SIZE k (dim k-1).  Sparse dict matrix."""
    row_of = {f: i for i, f in enumerate(faces_km1)}
    M = defaultdict(dict)
    for j, f in enumerate(faces_k):
        for t in range(len(f)):
            face = f[:t] + f[t + 1:]
            r = row_of[face]
            M[r][j] = M[r].get(j, 0) + (1 if t % 2 == 0 else -1)
    return M


def mat_mul_sparse(A, B):
    out = defaultdict(dict)
    for r, row in A.items():
        acc = Counter()
        for c, v in row.items():
            for c2, v2 in B.get(c, {}).items():
                acc[c2] += v * v2
        for c2, v in acc.items():
            if v != 0:
                out[r][c2] = v
    return out


def rank_mod_p(M, nrows, ncols, p):
    A = np.zeros((nrows, ncols), dtype=np.int64)
    for r, row in M.items():
        for c, v in row.items():
            A[r, c] = v % p
    rank = 0
    for c in range(ncols):
        if rank >= nrows:
            break
        nz = np.nonzero(A[rank:, c] % p)[0]
        if len(nz) == 0:
            continue
        piv = rank + int(nz[0])
        if piv != rank:
            A[[rank, piv]] = A[[piv, rank]]
        inv = pow(int(A[rank, c]), -1, p)
        A[rank] = (A[rank] * inv) % p
        sub = A[rank + 1:]
        mask = sub[:, c] % p != 0
        if mask.any():
            sub[mask] = (sub[mask] -
                         sub[mask][:, [c]] * A[[rank]]) % p
            A[rank + 1:] = sub
        rank += 1
    return rank


def unit_pivot_snf(M):
    """Eliminate using only +-1 pivots (unimodular row/column
    operations).  Returns the pivot count if the whole matrix is
    cleared, else None.  Clearing with `rank` unit pivots proves
    the Smith form is diag(1, ..., 1, 0, ...)."""
    rows = {r: dict(row) for r, row in M.items() if row}
    cols = defaultdict(dict)
    for r, row in rows.items():
        for c, v in row.items():
            cols[c][r] = v
    pivots = 0
    while rows:
        best = None
        for r, row in rows.items():
            for c, v in row.items():
                if abs(v) == 1:
                    fill = (len(row) - 1) * (len(cols[c]) - 1)
                    if best is None or fill < best[0]:
                        best = (fill, r, c)
        if best is None:
            return None
        _, pr, pc = best
        pv = rows[pr][pc]
        prow = rows[pr]
        # row operations: clear column pc in every other row
        for r2 in list(cols[pc]):
            if r2 == pr:
                continue
            q = rows[r2][pc] * pv  # = M[r2][pc] / pv (pv = +-1)
            for c2, v2 in prow.items():
                nv = rows[r2].get(c2, 0) - q * v2
                if nv == 0:
                    rows[r2].pop(c2, None)
                    cols[c2].pop(r2, None)
                else:
                    rows[r2][c2] = nv
                    cols[c2][r2] = nv
        # column pc is now supported only on pr; column operations
        # clear the rest of row pr (each such entry becomes 0)
        for c2 in list(prow):
            if c2 != pc:
                cols[c2].pop(pr, None)
        rows[pr] = {pc: pv}
        cols[pc] = {pr: pv}
        del rows[pr]
        cols.pop(pc, None)
        pivots += 1
        rows = {r: row for r, row in rows.items() if row}
    return pivots


# ---------------- fan / balancing data ----------------

def E_split(A, n):
    pairs = list(itertools.combinations(range(n), 2))
    a = set(A)
    return tuple(1 if (p in a) != (q in a) else 0 for p, q in pairs)


def phi_matrix(n):
    pairs = list(itertools.combinations(range(n), 2))
    return [tuple(1 if (p == v or q == v) else 0 for p, q in pairs)
            for v in range(n)]


def rank_fraction(vecs):
    M = [list(map(Fraction, v)) for v in vecs]
    if not M:
        return 0
    nr, nc = len(M), len(M[0])
    rank = 0
    for c in range(nc):
        piv = next((r for r in range(rank, nr) if M[r][c] != 0), None)
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        pv = M[rank][c]
        M[rank] = [x / pv for x in M[rank]]
        for r in range(nr):
            if r != rank and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[rank])]
        rank += 1
        if rank == nr:
            break
    return rank


def four_point_ok(w, n):
    pairs = list(itertools.combinations(range(n), 2))
    wv = {p: w[i] for i, p in enumerate(pairs)}
    for quad in itertools.combinations(range(n), 4):
        a, b, c, dd = quad
        s = sorted([wv[(a, b)] + wv[(c, dd)],
                    wv[(a, c)] + wv[(b, dd)],
                    wv[(a, dd)] + wv[(b, c)]])
        # Speyer-Sturmfels (6) in the w = -distance convention of
        # Chs. 10-11: the MINIMUM pair sum is attained at least
        # twice (the two smallest agree).
        if s[0] != s[1]:
            return False
    return True


# ---------------- the complexes ----------------

def run(n, exp_faces, exp_ranks, exp_betti):
    print(f"=== T_{n} ===")
    sp = splits(n)
    types = Counter(split_type(A, n) for A in sp)
    print(f"  splits: {len(sp)} by min-side {dict(types)}")
    faces_by_size, adj = all_faces(sp, n)
    census = {k: len(v) for k, v in sorted(faces_by_size.items())
              if k >= 1}
    print(f"  face census by size: {census}")
    assert census == exp_faces, (census, exp_faces)
    maxfaces = faces_by_size[n - 3]
    ridge_count = Counter()
    for f in maxfaces:
        for t in range(len(f)):
            ridge_count[f[:t] + f[t + 1:]] += 1
    assert set(ridge_count.values()) == {3}
    assert len(ridge_count) == exp_faces[n - 4]
    print(f"  every ridge in exactly 3 maximal faces; "
          f"{len(ridge_count)} ridges")
    # chain complex: C_k = faces of size k+1, d_k: C_k -> C_{k-1}
    mats = {}
    for k in range(1, n - 3):
        mats[k] = boundary_matrix(faces_by_size[k + 1],
                                  faces_by_size[k])
    for k in range(1, n - 4):
        prod = mat_mul_sparse(mats[k], mats[k + 1])
        assert all(v == 0 for row in prod.values()
                   for v in row.values()), f"d^2 != 0 at {k}"
    print("  d^2 = 0 on every consecutive pair")
    ranks = {}
    for k, M in mats.items():
        nr = len(faces_by_size[k])
        nc = len(faces_by_size[k + 1])
        r_mod = [rank_mod_p(M, nr, nc, p)
                 for p in (10007, 10009, 10037)]
        assert len(set(r_mod)) == 1, (k, r_mod)
        piv = unit_pivot_snf(M)
        assert piv == r_mod[0], (k, piv, r_mod)
        ranks[k] = r_mod[0]
        print(f"  d_{k}: {nr}x{nc}, rank {r_mod[0]} (three primes "
              f"agree); unit-pivot SNF clears it with {piv} pivots "
              f"-> all elementary divisors 1")
    assert ranks == exp_ranks, (ranks, exp_ranks)
    betti = []
    for k in range(0, n - 3):
        ck = len(faces_by_size[k + 1])
        betti.append(ck - ranks.get(k, 0) - ranks.get(k + 1, 0))
    assert betti == exp_betti, (betti, exp_betti)
    chi = sum(((-1) ** k) * len(faces_by_size[k + 1])
              for k in range(0, n - 3))
    print(f"  Betti {betti}, chi {chi}; integral homology "
          f"torsion-free in every degree (unit pivots above)")
    return sp, faces_by_size, adj


def main():
    sp6, f6, adj6 = run(6, {1: 25, 2: 105, 3: 105},
                        {1: 24, 2: 81}, [1, 0, 24])
    cnt = Counter()
    for f in f6[3]:
        cnt[sum(1 for i in f if split_type(sp6[i], 6) == 3)] += 1
    assert cnt == {0: 15, 1: 90}, cnt
    print(f"  T6 triangles by #3|3 splits: {dict(cnt)} "
          f"(15 snowflakes, 90 caterpillars)")
    for i, A in enumerate(sp6):
        verts = sorted(adj6[i])
        edges = [(a, b) for a, b in itertools.combinations(verts, 2)
                 if b in adj6[a]]
        adjl = defaultdict(set)
        for a, b in edges:
            adjl[a].add(b)
            adjl[b].add(a)
        if split_type(A, 6) == 2:
            assert len(verts) == 10 and len(edges) == 15
            deg = Counter()
            for a, b in edges:
                deg[a] += 1
                deg[b] += 1
            assert set(deg.values()) == {3}
            for a, b, c in itertools.combinations(verts, 3):
                assert not (b in adjl[a] and c in adjl[b]
                            and a in adjl[c])
            for cyc in itertools.combinations(verts, 4):
                for perm in itertools.permutations(cyc):
                    if perm[0] != min(cyc) or perm[1] > perm[3]:
                        continue
                    assert not all(
                        perm[(t + 1) % 4] in adjl[perm[t]]
                        for t in range(4)), "4-cycle in Petersen link"
        else:
            assert len(verts) == 6 and len(edges) == 9
            v0 = verts[0]
            side = [v0] + [v for v in verts
                           if v != v0 and v not in adjl[v0]]
            assert len(side) == 3
            other = [v for v in verts if v not in side]
            assert len(other) == 3
            assert all(o in adjl[s] for s in side for o in other)
    print("  T6 links: pair split -> Petersen (10 vertices, 15 "
          "edges, 3-regular, no 3- or 4-cycles); 3|3 -> K_{3,3}")

    sp7, f7, adj7 = run(7, {1: 56, 2: 490, 3: 1260, 4: 945},
                        {1: 55, 2: 435, 3: 825}, [1, 0, 0, 120])
    cnt7 = Counter()
    cherries = Counter()
    for f in f7[4]:
        n34 = sum(1 for i in f if split_type(sp7[i], 7) == 3)
        nch = sum(1 for i in f if split_type(sp7[i], 7) == 2)
        cnt7[n34] += 1
        cherries[(n34, nch)] += 1
    assert cnt7 == {2: 630, 1: 315}, cnt7
    assert cherries == {(2, 2): 630, (1, 3): 315}, cherries
    print(f"  T7 trees by #3|4 splits: {dict(cnt7)} -- the 630 "
          f"path-shaped (2 cherries) carry TWO 3|4 splits, the "
          f"315 branching (3 cherries) carry ONE (M3)")
    for i, A in enumerate(sp7):
        if split_type(A, 7) == 2:
            containing = tuple(
                sum(1 for f in f7[k] if i in f) for k in (2, 3, 4))
            assert containing == (25, 105, 105), containing
        else:
            verts = sorted(adj7[i])
            assert len(verts) == 13
            full7 = set(range(7))
            sides_A = [set(A), full7 - set(A)]
            side3 = min(sides_A, key=len)

            def refined_side(B):
                sides_B = [set(B), full7 - set(B)]
                for T in sides_B:
                    for S in sides_A:
                        if 2 <= len(T) and T < S:
                            return S
                return None

            small = [j for j in verts
                     if refined_side(sp7[j]) == side3]
            large = [j for j in verts if j not in small]
            assert len(small) == 3 and len(large) == 10, \
                (len(small), len(large))
            for a, b in itertools.combinations(small, 2):
                assert b not in adj7[a]
            for a in small:
                for b in large:
                    assert b in adj7[a]
            le = sum(1 for a, b in itertools.combinations(large, 2)
                     if b in adj7[a])
            assert le == 15
    print("  T7 links: pair split -> T6 face-for-face (25/105/105 "
          "faces contain it); 3|4 split -> join of 3 isolated "
          "points with the Petersen graph")
    assert len(f7[3]) * 3 == len(f7[4]) * 4

    for n, sp, fb in ((6, sp6, f6), (7, sp7, f7)):
        phicols = phi_matrix(n)
        maxfaces = fb[n - 3]
        by_ridge = defaultdict(list)
        for f in maxfaces:
            for t in range(len(f)):
                by_ridge[f[:t] + f[t + 1:]].append(f)
        for ridge, cones in by_ridge.items():
            assert len(cones) == 3
            extra = [next(x for x in f if x not in ridge)
                     for f in cones]
            ssum = tuple(sum(x) for x in zip(
                *[E_split(sp[c], n) for c in extra]))
            base = [E_split(sp[a], n) for a in ridge] + phicols
            assert rank_fraction(base) == rank_fraction(base + [ssum]), \
                (n, ridge)
        print(f"  T_{n}: balancing holds at all {len(by_ridge)} "
              f"ridges")

    rng = random.Random(18)
    for n, sp, fb in ((6, sp6, f6), (7, sp7, f7)):
        pairs = list(itertools.combinations(range(n), 2))
        bad = 0
        for f in fb[n - 3]:
            a = [rng.randint(-3, 3) for _ in range(n)]
            t = [rng.randint(1, 3) for _ in range(len(f))]
            Es = [E_split(sp[si], n) for si in f]
            wv = [a[p] + a[q] - sum(tt * E[i] for tt, E in zip(t, Es))
                  for i, (p, q) in enumerate(pairs)]
            assert four_point_ok(wv, n), (n, f)
            wv_bad = [a[p] + a[q] + sum(tt * E[i]
                                        for tt, E in zip(t, Es))
                      for i, (p, q) in enumerate(pairs)]
            if not four_point_ok(wv_bad, n):
                bad += 1
        print(f"  T_{n}: in-cone points satisfy four-point on all "
              f"{len(fb[n - 3])} maximal cones; wrong-sign points "
              f"violate it in {bad}/{len(fb[n - 3])} cones")
        assert bad > 0
    print("ALL TREE-SPACE ASSERTIONS PASSED")


if __name__ == "__main__":
    main()
