#!/usr/bin/env python3
"""Chapter 18 (Deep Dive 5) -- Briefs as Essays.  DRAFT program, Phase 1.

Assembled 2026-12-02 for the Phase 1 draft of Chapter 18.  Unlike
Chapters 14-17, this chapter converts BRIEFS (letters), not study-day
sessions: there is no Day-code behind any of the four essays (checked
2026-12-01: hidden_files/code/ holds nothing for Welschinger, Bezout,
Block-Gottsche, or T6/T7 beyond the Day 10/11 Grassmannian/Petersen
material already shipped as Chs. 10-11).  Every number in the briefs
is therefore a CLAIM until Phase 2 re-derives it.

What this Phase 1 program DOES assert (and only this):
  - the internal arithmetic consistency of the briefs' stated data:
    polynomial evaluations at q = +/-1, the W(r) = 8 - 2r table sums,
    the mod-2 collapse count, split censuses from binomial coefficients,
    Euler characteristics, Betti numbers FROM the briefs' claimed
    boundary ranks, and the incidence double-counts;
  - the determinant arithmetic behind the Bezout essay's smoothness
    claim (every pair of primitive edge directions of the tropical
    line / smooth conic has |det| = 1);
  - agreement of the Welschinger essay's 1+5+3 shape split with the
    ESTABLISHED Day-3 enumeration (N = 4+5+3 = 12, three shapes --
    study log Day 3, verified in-code at the time).

What this program does NOT do -- Phase 2's job, stated plainly:
  1. Implement Brugalle-Mikhalkin Def. 3.8 (arXiv:0812.3354) on the
     nine marked floor diagrams and reproduce Table 1 row by row
     (the r >= 1 rows, with their -1 entries, are the real test).
  2. Re-run the Bezout epsilon-nudges from Morrison's definitions,
     including the Exercise 7 dual-area check.
  3. Derive the Block-Gottsche polynomials from the refined
     multiplicity definition, and reproduce the s > 0 rows.
  4. Build the T6/T7 split complexes, compute the boundary-map ranks
     (24, 81 for T6; 55, 435, 825 for T7), and run the T6 Smith
     normal form in the fundamental-cycle basis (all diagonal 1s).
  The T7 integral degree-2 group stays OPEN even in the briefs
  (rationally zero, so at most finite torsion; no integer cycle
  basis yet) -- this program records it as open, not settled.

Sources: Brugalle & Mikhalkin, arXiv:0812.3354 (Def. 3.8, Thm. 3.9,
Ex. 3.10 / Table 1); Welschinger, Invent. Math. 162 (2005);
Block & Gottsche refined multiplicities as reported in the brief
(cross-check: Brugalle--Jaramillo Puentes; correction source:
Nicaise--Payne--Schroeter); Morrison's tropical geometry notes
(Bezierout stable intersection, as reported in the brief);
Speyer & Sturmfels, arXiv:math/0304218, Thm. 3.4 (tree space).
"""
from fractions import Fraction
from math import comb, factorial


def laurent_eval(poly, q):
    """poly: dict exponent -> coefficient (integers).  q: Fraction."""
    return sum(c * q ** e for e, c in poly.items())


def main():
    # ------------------------------------------------------------------
    # Essay 1 -- Welschinger: Table 1 arithmetic (brief's claim, sourced
    # 2026-12-01 to Brugalle-Mikhalkin arXiv:0812.3354, Ex. 3.10).
    # ------------------------------------------------------------------
    # Complex multiplicities of the nine marked diagrams: 4, then 1 x 8.
    mu_c = [4] + [1] * 8
    assert len(mu_c) == 9 and sum(mu_c) == 12  # N(Delta_3, 0) = 12
    # r = 0 row of real multiplicities: 0, then 1 x 8.
    mu_r0 = [0] + [1] * 8
    assert sum(mu_r0) == 8  # W_3 = 8
    # The mod-2 collapse: at r = 0 the real count is the complex count
    # mod 2, diagram by diagram.
    assert all(mr == mc % 2 for mr, mc in zip(mu_r0, mu_c))
    assert sum(mc % 2 for mc in mu_c) == 8
    # The full answer key: W(Delta_3, r) = 8 - 2r for r = 0..4.
    assert [8 - 2 * r for r in range(5)] == [8, 6, 4, 2, 0]
    # Shape split 1+5+3: agrees with the ESTABLISHED Day-3 enumeration
    # (one shape with mu=4 and 1 marking; two shapes with mu=1 and
    # 5 and 3 markings; contributions 4+5+3 = 12).
    day3 = [(4, 1), (1, 5), (1, 3)]  # (mu, #markings) per shape
    assert sum(mu * mk for mu, mk in day3) == 12
    assert sorted(mk for _, mk in day3) == [1, 3, 5]
    print("Essay 1 (Welschinger): Table 1 arithmetic consistent; "
          "1+5+3 split matches Day 3.  Def. 3.8 NOT yet implemented "
          "-- Phase 2.")

    # ------------------------------------------------------------------
    # Essay 2 -- Bezout: determinant arithmetic + claimed totals.
    # ------------------------------------------------------------------
    # Primitive directions of the tropical line and of every edge of
    # the smooth conic (Ch. 2): (1,0), (0,1), (-1,-1) and parallels.
    dirs = [(1, 0), (0, 1), (-1, -1)]
    for i in range(3):
        for j in range(i + 1, 3):
            (a, b), (c, d) = dirs[i], dirs[j]
            assert abs(a * d - b * c) == 1  # smooth: every det is 1
    # Claimed stable-intersection totals (brief): each equals d1*d2.
    assert 1 == 1 * 1          # line vs line (shared east ray)
    assert 1 + 1 == 1 * 2      # line vs conic, transverse position
    assert 1 + 1 == 1 * 2      # line vs conic, shared-segment position
    print("Essay 2 (Bezout): all pairwise |det| = 1 (smoothness); "
          "claimed totals 1, 2, 2 match d1*d2.  Nudges NOT yet "
          "re-run from Morrison's definitions -- Phase 2.")

    # ------------------------------------------------------------------
    # Essay 3 -- Block-Gottsche: polynomial evaluations (brief's claim;
    # cross-check source: Brugalle--Jaramillo Puentes).
    # ------------------------------------------------------------------
    g3 = {1: 1, 0: 10, -1: 1}                    # G_3(q) = q + 10 + 1/q
    assert laurent_eval(g3, Fraction(1)) == 12   # complex count
    assert laurent_eval(g3, Fraction(-1)) == 8   # real count
    elevator = {1: 1, 0: 2, -1: 1}               # q + 2 + 1/q
    assert laurent_eval(elevator, Fraction(1)) == 4
    assert laurent_eval(elevator, Fraction(-1)) == 0
    # The other eight diagrams contribute the constant 8 at both ends:
    assert g3[0] - elevator[0] == 8 and 12 - 4 == 8 and 8 - 0 == 8
    g4 = {3: 1, 2: 13, 1: 94, 0: 404, -1: 94, -2: 13, -3: 1}
    assert laurent_eval(g4, Fraction(1)) == 620   # Day-3 Kontsevich
    assert laurent_eval(g4, Fraction(-1)) == 240  # real quartic count
    # Palindromicity (q <-> 1/q symmetry) of both polynomials:
    for poly in (g3, g4):
        assert all(poly[e] == poly[-e] for e in poly)
    print("Essay 3 (Block-Gottsche): G_3 and G_4 evaluations "
          "12/8 and 620/240 check; elevator dies at q = -1.  "
          "Derivation from the refined definition + s > 0 rows "
          "NOT done -- Phase 2.")

    # ------------------------------------------------------------------
    # Essay 4 -- Tree space: censuses, Euler, Betti-from-claimed-ranks,
    # incidence double-counts (briefs' claims).
    # ------------------------------------------------------------------
    # T6 splits: pair-isolating C(6,2) = 15; 3|3 splits C(6,3)/2 = 10.
    assert comb(6, 2) == 15 and comb(6, 3) // 2 == 10
    v6, e6, f6 = 25, 105, 105
    assert v6 - e6 + f6 == 25 == 1 + factorial(6 - 2)  # chi = 1 + 24
    assert 15 + 90 == f6  # snowflakes + caterpillars
    r1, r2 = 24, 81       # claimed boundary ranks for T6
    assert v6 - r1 == 1                    # b0
    assert e6 - r1 - r2 == 0               # b1
    assert f6 - r2 == 24                   # b2
    # Incidence: 105 triangles x 3 ridges = 105 ridges x 3 triangles.
    assert f6 * 3 == e6 * 3
    # T7 splits: C(7,2) = 21 pair; C(7,3) = 35 of type 3|4.
    assert comb(7, 2) == 21 and comb(7, 3) == 35
    v7, e7, f7, t7 = 56, 490, 1260, 945
    assert v7 - e7 + f7 - t7 == -119 == 1 - factorial(7 - 2)
    assert 630 + 315 == t7  # path/2-cherry + branching/3-cherry trees
    s1, s2, s3 = 55, 435, 825  # claimed boundary ranks for T7
    assert v7 - s1 == 1
    assert e7 - s1 - s2 == 0
    assert f7 - s2 - s3 == 0
    assert t7 - s3 == 120
    # Incidence: every triple in exactly 3 trees; each tree has
    # C(4,3) = 4 triples (4 internal edges).
    assert f7 * 3 == t7 * comb(4, 3)
    print("Essay 4 (tree space): T6/T7 censuses, Euler "
          "characteristics (25, -119), Betti numbers from the "
          "claimed ranks ((1,0,24), (1,0,0,120)) and incidence "
          "counts all consistent.  Boundary ranks + T6 SNF NOT "
          "yet recomputed -- Phase 2.  T7 integral H_2 OPEN.")

    print("ALL CHAPTER-18 PHASE-1 CONSISTENCY ASSERTIONS PASSED "
          "(heavy reproductions deferred to Phase 2 -- see header)")


if __name__ == "__main__":
    main()
