#!/usr/bin/env python3
"""
Chapter 19 (Open Problems) -- Phase 1 CONSISTENCY program.

Like Chapter 18's Phase 1 program, this asserts ONLY the internal
arithmetic of the data the chapter quotes: the closed side of each
open thread (the evidence the invitation stands on). It asserts
NOTHING about the open parts themselves:

  * 1035 tetrahedra for trop Gr(3,6) is QUOTED from Speyer-Sturmfels
    Thm 3.6, not derived here. Phase 2 must check it against the paper.
  * 3476 degree-4 chain monomials for U(5,6) is QUOTED from the study
    log (Days 17/21). No surviving probe code re-runs it (checked
    2026-12-04: no match in hidden_files/code). Phase 2 must reproduce
    the count from scratch before the chapter may call it checked.
  * The degree-7 Jacobian [2, 98350, 688450] is QUOTED from the
    "Tropical Septic" brief (2026-10-31), a letter, not a study
    session: no code, summary or run log for degree 7 survives.
    This program checks the brief's INTERNAL arithmetic only.
    Phase 2's job is to re-run the Day-21 pipeline at degree 7.
  * The relative genus-1 target N_1^{3,irr}(0,[1,1]) has no number
    at all yet; nothing is asserted about it.
  * The Berkovich retraction is a reading problem; no numbers.

Run: python3 ch19_chapter_program_draft.py
"""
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

print("ALL CHAPTER-19 PHASE-1 CONSISTENCY ASSERTIONS PASSED")
print("quoted, NOT derived: Gr(3,6) tetrahedra =", QUOTED_TETRAHEDRA_GR36,
      "| rank-5 monomials =", QUOTED_RANK5_MONOMIALS,
      "| degree-7 factors =", brief7)
