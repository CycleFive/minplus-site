#!/usr/bin/env python3
"""Chapter 18 Phase 2 -- Essay 1, FINAL verification program.

Implements Brugalle-Mikhalkin Definition 3.8 (arXiv:0812.3354,
sec. 3.2) on the nine marked floor diagrams of Delta_3 (enumerated
by the Day-3 machinery) and reproduces Example 3.10 / Table 1 row
by row:  mu^R_r signatures for all nine diagrams, row sums
W(Delta_3, r) = 8 - 2r.

The reading of Def. 3.8 used here (each clause checked against the
paper's TeX, retrieved 2026-12-03):
  * s = 8; the r-pairs are {s-2k+1, s-2k+2}, k = 1..r;
  * Im(m, r) = the r-pairs whose two marked elements are NOT
    adjacent, where adjacent means: one is a floor and the other
    is an elevator incident to that floor (the paper does not gloss
    "adjacent"; the edge-edge and floor-floor readings were tried
    and FAIL Table 1 at r = 2 -- see the variant run in
    ch18_phase2_welschinger.py and the Phase 2 log);
  * rho swaps the two labels of each pair in Im(m, r);
  * (D, m) is r-real iff some phi in Aut(D) has phi(m(i)) =
    m(rho(i)) for all i;
  * o_r = half the number of floors in m(Im(m, r)) with odd
    divergence (every floor of a Delta_3 diagram has div = 1,
    asserted below, so o_r counts those floors, halved; the count
    is asserted even);
  * A = Edge(D) minus the edges carrying one of the first s - 2r
    labels; mu^R_r = (-1)^{o_r} prod_{e in A} w(e);
  * mu^R_r = 0 if (D, m) is not r-real, or if some even-weight
    edge does not contain a point of m(Im(m, r)) -- "contains a
    point" read as: the edge itself or one of its endpoint floors
    lies in m(Im(m, r)).  (The stricter reading -- the edge itself
    -- gives the same table for Delta_3; recorded, not hidden.)
"""
import importlib.util
import sys
from collections import Counter

sys.path.insert(0, ".")
spec = importlib.util.spec_from_file_location(
    "w_explore", "ch18_phase2_welschinger.py")
w = importlib.util.module_from_spec(spec)
# reuse the machinery without running its main()
import types
src = open("ch18_phase2_welschinger.py").read().replace(
    'if __name__ == "__main__":\n    main()', "")
mod = types.ModuleType("w_machinery")
exec(compile(src, "ch18_phase2_welschinger.py", "exec"), mod.__dict__)

day03 = mod.day03
S = 8
TABLE1 = mod.TABLE1


def main():
    shapes = list(day03.floor_diagram_shapes(3))
    assert len(shapes) == 3
    rows = []
    print("marked diagrams of Delta_3 (Def. 3.8, incidence reading):")
    for (inf, fin) in shapes:
        elems, auts, marks = mod.marked_diagrams(3, inf, fin)
        adj = mod.adjacency_matrix(elems, inf, fin, 'incidence')
        # every floor has divergence exactly 1 (odd)
        for v in range(3):
            inw = inf[v] + sum(wt for (i, j, wt) in fin if j == v)
            outw = sum(wt for (i, j, wt) in fin if i == v)
            assert inw - outw == 1
        for m in marks:
            sig_self = mod.real_multiplicities(
                3, inf, fin, elems, auts, m, adj, 'self')
            sig_endp = mod.real_multiplicities(
                3, inf, fin, elems, auts, m, adj, 'endpoints')
            assert sig_self == sig_endp  # readings agree on Delta_3
            rows.append(sig_self)
            print(f"  inf={inf} fin={fin} m={m} -> mu^R = {sig_self}")
    assert len(rows) == 9
    assert Counter(rows) == Counter(TABLE1), (Counter(rows),
                                              Counter(TABLE1))
    sums = [sum(s[r] for s in rows) for r in range(5)]
    assert sums == [8, 6, 4, 2, 0] == [8 - 2 * r for r in range(5)]
    print(f"row sums W(Delta_3, r) = {sums} = 8 - 2r  OK")
    print("ALL WELSCHINGER ASSERTIONS PASSED: Table 1 reproduced "
          "row by row from Def. 3.8 (nine signatures, incl. the "
          "-1 entries at r >= 2).")


if __name__ == "__main__":
    main()
