+++
title = "Open Problems"
description = "Part VIII — Help Wanted: the degree ladder's corrected two-factor prediction falsified by computation (degree 7 verified at three invariant factors, degree 8 computed at three factors, spine prime 47); the 3,476 rank-5 chain monomials of U(5,6) reproduced from scratch with their 35 S₆-orbits; and the 1035 tetrahedra of trop Gr(3,6) checked against Speyer–Sturmfels Theorem 3.6 itself — quoted, not computed."
weight = 19
[extra]
number = 19
part = "Part VIII — Help Wanted"
lead = "Every other chapter of this book ends with its claims checked. This one is a list of the claims that are not — re-derived from the study's actual end state, with four closed items struck in §19.8 and one prediction falsified by computation in §19.6."
+++


Every other chapter of this book ends with its
claims checked. This one is a list of the claims
that are *not* — the study's genuinely unfinished
threads, presented as invitations, not failures.
But a list of open problems is itself a claim, and
it can be wrong in the book's favourite way: it can
go stale. The outline this book was planned from
(2026-10-30) opens Part VIII with "Welschinger
`W₃ = 8` from a proper real source" — a problem
Chapter 18 then solved, sourcing and all, before
this chapter was even drafted. Four items in
total were struck while drafting (§19.8) — the
outline's opener among them, the rest from briefs
and the log. So this
chapter's first discipline is the one Chapter 18
taught: **re-derive the list from the study's
actual end state; strike what is closed; say what
closed it.**

> **The list, re-derived. Four threads survive from
> the outline: `trop Gr(3,6)` and its quoted 1035
> tetrahedra (§19.1 — the first Grassmannian where
> tree space breaks); the Berkovich retraction
> behind Parts V–VI (§19.2 — the chapter's one
> *reading* problem: the skeleton's combinatorics
> are verified, the retraction itself was never
> opened); rank-5 Chow rings (§19.3 — a concrete
> computational wall at 3,476 degree-4 chain
> monomials, reproduced from scratch in Phase 2); and relative genus-1 counts
> (§19.4 — machinery ready since Chapter 5, target
> number never run). Three more are the book's own
> leftovers: the general defect-cost formula above
> an arbitrary defect rank (§19.5 — two cases
> closed, the shape of the answer known, the
> formula not); the degree ladder (§19.6 — where
> the corrected two-factor prediction for degree 7
> was *falsified by a brief* — the septic letter's
> three factors, `ℤ/2 × ℤ/98350 × ℤ/688450` — and
> then *confirmed by re-run* in this chapter's
> Phase 2, which also climbed to degree 8); and
> the Vámós matroid's undrawn Bergman fan (§19.7 —
> 77 rays, no new mathematics, just a figure nobody
> has made). §19.8 is the struck list: what this
> chapter refuses to call open, and why.**

Each thread below gets the same four parts: what it
is, what the study computed toward it (with the
numbers, and their status), what blocks it, and
what a reader could try. The one exception is
§19.2, which has no computation behind it and gets
a reading-list shape instead — padding it with fake
computational detail would be exactly the sin this
chapter exists to avoid.

Sources: D. Speyer & B. Sturmfels, "The tropical
Grassmannian" (arXiv:math/0304218), Theorem 3.6 and
Corollary 3.7 (§19.1 — the 1035 is *their* number,
quoted, and checked against the paper in Phase 2);
D. Abramovich, L. Caporaso & S. Payne, "The
tropicalization of the moduli space of curves"
(arXiv:1212.0373), with M. Baker, S. Payne &
J. Rabinoff on curve skeletons (§19.2 — named,
unread by the study; the chapter says so rather
than summarising a paper it has not opened); the
study
log, Days 11–21, for the open lists this chapter
re-derives; and the brief "The Tropical Septic"
(2026-10-31) for §19.6's degree-7 claim — a claim
when this chapter was drafted, verified by re-run
in Phase 2 (see §19.6).

## 19.1 trop Gr(3,6): where tree space breaks

**What it is.** Chapters 10–11 built the tropical
Grassmannian in the one case where it is friendly:
`trop Gr(2,n)` is phylogenetic tree space — splits,
compatibility, fans you can draw, the Petersen graph
at `n = 5`. The next Grassmannian is `Gr(3,6)`:
3-dimensional subspaces of a 6-dimensional space,
20 Plücker coordinates (`C(6,3) = 20`, checked).
Speyer–Sturmfels describe its tropicalisation —
precisely, the reduced complex `𝒢‴₃,₆` (the
Grassmannian modulo its lineality space, cut with
the unit sphere) — as a **3-dimensional simplicial
complex with 65 vertices, 550 edges, 1395 triangles
and 1035 tetrahedra** (Theorem 3.6; the numbers are
the complex's f-vector, checked against the paper
itself in Phase 2 of this chapter). And, the
load-bearing clause, it is **not a flag complex**
(Corollary 3.7, *not* part of Theorem 3.6): its
maximal faces are not determined by their
pairwise-compatible parts. Theorem 5.4 names the
witnesses: **15 missing FFF triangles** — triples of
vertices, such as `{f₁₂₃₄, f₁₂₅₆, f₃₄₅₆}`, whose
three pairs are all edges but which span no
triangle. A flag complex has no such triple. In
tree space, compatibility of splits decides
everything (that is what a tree *is*); at
`Gr(3,6)` that principle fails for the first time.

**What the study computed.** Nothing toward
`Gr(3,6)` itself — and the chapter says so plainly.
What the study verified is the ground the problem
stands on: the whole `Gr(2,n)` story (Chapters
10–11, and the `T₆`/`T₇` complexes of Chapter 18,
censuses 25/105/105 and 56/490/1260/945 re-derived
in Phase 2 of that chapter), i.e. exactly the
intuition this problem breaks. The 1035 is
**quoted** from Theorem 3.6 — Phase 2 checked it
against the paper itself, not the study log (the
log, Day 11 open #5, repeated Days 17 and 21, had
the number right but the object wrong: a fan, with
the non-flag clause folded into the same theorem);
no session has recomputed a single tetrahedron.

**What blocks it.** Tree-space methods are
combinatorial — enumerate splits, test pairwise
compatibility. A non-flag complex cannot be built
that way: the maximal faces have to come from the
Plücker relations themselves, i.e. from a real
Gröbner-basis computation over the Grassmannian's
ideal, in 20 variables. The log's phrase, unchanged
since Day 11, is "needs real Gröbner work, a bigger
lift" — bigger in kind, not just in size.

**What a reader could try.** Start smaller than the
theorem: verify one non-flag witness. Find (from
the paper, or from a Gröbner package — Macaulay2 or
Singular both speak this language) a set of
tropical Plücker vectors pairwise in a common cone
but lying in no common maximal cone. That single
certificate is the difference between `Gr(2,6)` and
`Gr(3,6)`, and it fits in a paragraph — Theorem 5.4
even hands you the first witness (any of the 15 FFF
triangles above). The full 1035 is a computation to
*reproduce*, not to admire: Phase 2 checked the
number and its attribution against the paper;
reproducing it is left, honestly, as the invitation.

*Figure note (not a figure) — `trop Gr(3,6)` is
this chapter's first Honest-Box-by-omission: where
a picture would mislead (a huge complex, a
proof-only claim), the book says so instead of
drawing boxes with text in them. A picture of a
1035-tetrahedron complex would be a receipt, not a
drawing. The honest small picture — the non-flag
witness of the previous paragraph, drawn as the
small complex it is — is left to whoever takes up
the invitation above.*

## 19.2 The Berkovich retraction: the reading problem

**What it is.** Behind Parts V–VI stands a theorem
this book used but never opened: tree space `T₅`
is the *skeleton* of the Berkovich analytification
`M_{0,5}^an` (Abramovich–Caporaso–Payne, "The
tropicalization of the moduli space of curves",
arXiv:1212.0373 — the skeleton of the
Deligne–Mumford–Knudsen stack is the moduli space
of tropical curves; the curve-level skeleton theory
it builds on is Baker–Payne–Rabinoff's), and in
general
the moduli spaces the book drew as fans and graphs
are shadows — retraction images — of non-Archimedean
analytic spaces. Chapter 11 built the Petersen
graph as a fan and proved it Petersen; Chapter 16
computed its Jacobian; Chapter 18 nested the tree
spaces by cherry-collapse. Every one of those
chapters verified the *skeleton's* combinatorics.
None of them opened the analytic geometry: what
the retraction map is, why the skeleton is a strong
deformation retract of the analytification, and
what the fibres over the skeleton's points look
like.

**What the study computed.** The skeleton side,
completely — that is Chapters 10, 11, 16 and 18,
all verified. The retraction side, nothing: the
study log carries this thread as an open item from
Day 9 to Day 21 ("the retraction story itself is
still unread", Day 17 open #4) without a single
session turning to it. This is the chapter's one
genuinely *reading* problem, and it is framed as
one: the gap is a paper, not a program.

**What blocks it.** Not computation — background.
Berkovich spaces are the first object in this book
whose definition cannot be built from small numbers
in a page: points as multiplicative seminorms, the
analytic topology, then the skeleton as a subset
with its retraction. The book's reader contract
(no algebraic geometry assumed) is exactly what
this thread breaks, which is presumably why
twenty-one days of sessions kept walking past it
toward things that could be asserted in code.

**What a reader could try.** Read
Abramovich–Caporaso–Payne for the `M_{0,n}` case
only (with Baker–Payne–Rabinoff's curve case as the
on-ramp — their Remark 5.52 is where the moduli
answer was first suggested), with Chapter 11's
Petersen graph open beside it,
and answer one concrete question in writing: *what
is the fibre of the retraction over the centre of
one Petersen edge — over a tree with one bounded
edge of length `ℓ`?* Until someone can answer that
for `n = 5`, the book's use of the word "skeleton"
is borrowed, and this chapter flags it as borrowed.

## 19.3 Rank-5 Chow rings: a wall with a number on it

**What it is.** Chapters 9 and 14 computed Chow
rings of matroids and read off the intersection
numbers `m` — the mechanism behind Huh's
log-concavity work — at ranks 3 and 4. Rank 5 is
the next rung: the uniform matroid `U(5,6)`, whose
Chow ring's degree-4 part is where Poincaré duality
and Hard Lefschetz would have to be checked.

**What the study computed.** The wall's size —
stated by a Day-17 probe, then *reproduced from
scratch in Phase 2 of this chapter*, closing the
provenance gap Phase 1 flagged (the number had
lived only in log prose; no probe file survived).
The count, with its convention stated: `U(5,6)`
has **56 proper nonempty flats** (subsets of sizes
1–4: 6+15+20+15), and the degree-4 chain monomials
in those 56 variables — chains of flats with
exponents summing to 4 — number exactly
**3,476** (56 + 1080 + 1980 + 360 by the number of
distinct flats in the chain; two independent
counts agree). Include the top variable `x_E` and
the same enumeration gives 5,385 — the 3,476 is
the proper-flats convention, which is the one the
Chow ring's top degree uses. And the second
number §19.3 asked for is now known too: the
3,476 monomials fall into exactly **35 orbits**
under `S₆` acting on the ground set (Burnside's
lemma and direct canonical-form enumeration
agree). One more Phase 2 correction to the
section's own framing: `U(5,6)`'s intersection
numbers are *not* behind the wall — `m =
(1,5,10,10,5)` is a single Möbius computation
(the reduced characteristic polynomial
`t⁴ − 5t³ + 10t² − 10t + 5`), verified in
Phase 2. What *is* verified from the shipped
chapters is the ladder below: `U(3,5)`'s
`m = (1,4,6)` and `U(4,6)`'s `m = (1,5,10,10)`,
log-concavity included.

**What blocks it.** Not the numbers above — the
*ring-level* check. Poincaré duality and Hard
Lefschetz at rank 5 mean building the degree
pairings over the full graded ring (the degree-4
part alone is the 3,476-monomial basis), and the
naive route — eliminate sparsely over that basis —
is the wrong size, as Day 17's log already said.
The named candidate fix is **symmetry reduction**:
run the elimination on the **35 orbit
representatives** Phase 2 counted, not on 3,476
individuals. Nobody has written that reduction;
but it is now a plan with a size on it, not a
slogan.

**What a reader could try.** The two measuring
steps are done (Phase 2: 3,476 reproduced, 35
orbits counted — both programs are in this
chapter's bundle). The remaining step is the
reduction itself: build the `S₆`-orbit basis of
the degree-4 monomials, write the pairing in that
basis, and check Poincaré duality on 35
representatives. A wall you have measured yourself
is a different thing from a wall you were told
about; a wall reduced to 35 cases is a weekend.

## 19.4 Relative genus-1 counts: machinery ready, number never run

**What it is.** Chapter 5 counted rational curves
with tangency conditions — relative floor diagrams,
`N₀³(0,[1,1]) = 36`, `N₀³([0,1],1) = 10`, verified
per shape. Chapter 6 added genus: cycles in the
floor diagram, `b₁ = g`. Put the two together and
the next numbers in the table are the **relative
genus-1 counts**, the standing example being
`N₁^{3,irr}(0,[1,1])`: genus-1 (one cycle) degree-3
curves, irreducible, with the tangency profile
Chapter 5 used. Genus 0 with tangency is done;
genus 1 without tangency is done (`N_{3,1} = 1`,
Chapter 6); the combination was never run.

**What the study computed.** The machinery, twice
over, and one honest negative datum: an early
enumeration (Day 5's log) searched a relative
setting on 3 floors and found **zero** genus-1
diagrams — evidence about that search's shape
space, not about the count, and the chapter carries
it as exactly that. The target number itself has
never been computed by the study, by any route; no
classical cross-check value is quoted here either,
because the study never recorded one it trusted.

**What blocks it.** Honestly: not a wall, a
calendar. The log carried this item as open #2 on
essentially every day from Day 8 to Day 21 — the
longest-lived open item in the study — while each
session's machinery went to a different chapter.
The genus-1 relative enumeration needs the
Chapter 5 relative machinery and the Chapter 6
cycle extension *in the same program*, with the
marking and multiplicity rules of both, and the
per-shape (not just total) cross-checking habit
Chapter 5 established. It is a real session's work,
not a weekend exercise, and fourteen days of
deferral is the evidence.

**What a reader could try.** Run the absolute case
first as a control — reproduce Chapter 6's
`N_{3,1} = 1` with the relative code at trivial
tangency — then turn the tangency on. A relative
genus-1 program that cannot first reproduce the
absolute genus-1 number has told you where its bug
is before it tells you anything else.


## 19.5 The general defect-cost formula: two cases, one shape, no formula

**What it is.** Chapter 14 introduced one defect —
one place where a matroid stops being uniform —
and measured what it costs the intersection
numbers, entry by entry. Chapter 15 priced a
second family. The open problem is the general
statement both chapters pointed at: *a formula for
the cost, above the defect rank, for an arbitrary
defect.*

**What the study computed — both cases, verified.**
A rank-2 defect (one collinear triple, Chapter 14):
uniform `U(4,6)` has `m = (1,5,10,10)`, the defect
matroid has `(1,5,9,7)`, cost

```
(1,5,10,10) − (1,5,9,7) = (0, 0, 1, 3).
```

A rank-3 defect (the circuit-hyperplane family,
Chapters 14–15): `U(4,8)` has `m = (1,7,21,35)`,
the Vámós matroid has `(1,7,21,30)`, cost
`(0,0,0,5)` — and `k` in place of 5 for `k`
circuit-hyperplanes. Chapter 14 also closed what
looked like a sub-problem: the rank-2 cost's growth
from 1 (at `m₂`) to 3 (at `m₃`) is per-flat Möbius
bookkeeping (`w₃: −20 → −16`), not a mystery. Both
cost vectors are re-asserted in this chapter's
Phase 1 program.

**What blocks it.** The general formula must have
a known shape — Chapter 14 proved the shape's
first half: `m_k` is a cumulative Whitney sum, so
**a defect first seen at rank `j` costs nothing
before `m_j`** — cost zero below the defect rank,
which both computed cases obey (`(0,0,·,·)` for
rank 2, `(0,0,0,·)` for rank 3). What is missing
is the second half: a closed form for the entries
*at and above* `j` in terms of the defect's own
data (its flats, its Möbius values), valid for a
defect that is neither a single triple nor a
circuit-hyperplane family. Two data points and a
vanishing theorem do not make a formula; they make
a well-posed question.

**What a reader could try.** Compute a third case
that is neither family: two *disjoint* collinear
triples in rank 4. The shape theorem predicts the
cost still starts at `m₂`; the per-flat bookkeeping
of Chapter 14 makes a prediction for the entries
if the two defects do not interact — and whether
they interact is itself checkable in code, by the
same three routes (Feichtner–Yuzvinsky, Möbius,
Björner) the book has used since Chapter 9. A third
point, agreeing or not, is what turns §19.5 from a
question into a conjecture.

![Figure 19.1 — the defect-cost shape: the two verified cost vectors (0,0,1,3) and (0,0,0,5) drawn as bars over m₀…m₃, the zero region below each defect rank shaded and labelled with its rank, and the region above the rank marked — in the drawing, not just the caption — as the part no formula yet covers](figures/ch19-defect-shape.svg)

*Figure 19.1 — the cost vectors are small enough
to draw honestly and the figure's subject is the
shape: zeros first, then cost, with the boundary
at the defect rank. The generator asserts both
vectors (as the chapter program does) before
rendering.*

## 19.6 The degree ladder: the prediction that died in a letter

**What it is.** Chapters 3 and 17 built one
family — heights `c(i,j) = i² + j² + ij` over the
degree-`d` triangle (Chapter 2's conic used
`i² + j²` with a bump; the `ij` family starts with
the cubic) — and the study climbed it:
genus `= (d−1)(d−2)/2` (the interior lattice
points), the skeleton a gluing of hexagonal cycles,
and a sandpile group — the Jacobian — computed at
each rung. The ladder's verified rungs:

```
d    genus   Jac(skeleton)              order        factors
3    1       ℤ/6                        6            1
4    3       ℤ/7 × ℤ/28                196          2
5    6       ℤ/82 × ℤ/410              33,620       2
6    10      ℤ/3152 × ℤ/9456           29,805,312   2
7    15      ℤ/2 × ℤ/98350 × ℤ/688450  135,418,115,000   3
8    21      ℤ/4 × ℤ/19803168 × ℤ/39606336  3,137,323,702,689,792   3
```

(Degrees 3–6 verified in study sessions — Days
2, 18, 19, 21. Degree 7 was verified later: the
re-run of 2026-12-05, this chapter's Phase 2
structure pass, and the referee's independent run
all give the same three factors — see below.
Degree 8 was computed in Phase 2, in this
chapter's own verification pass. Each order is
the product of its factors, and `29,805,312 =
2⁸·3·197²`, `33,620 = 2²·5·41²`, `196 = 2²·7²`,
`135,418,115,000 = 2³·5⁴·7³·281²`,
`3,137,323,702,689,792 = 2¹³·3⁴·7²·11²·19²·47²`.)

**Predict first — the prediction, as corrected.**
Day 21's session first stated the pattern as
"exactly two invariant factors at every degree" —
and Lothrop caught it the same day: degree 3 has
*one* factor, the cyclic `ℤ/6`. The corrected
statement (factor counts `1, 2, 2, 2` across
degrees 3–6) makes the degree-7 prediction
precise and falsifiable: **two nontrivial invariant
factors at degree 7, under the degrees-≥4 pattern**,
together with `(d−3)² = 16` all-interior faces at
`d = 7` (the verified counts at degrees 3–6 are
`0, 1, 4, 9`). This chapter does not copy Day 21's
figure or code, which still carry the old "exactly
TWO" wording — the numbers were never wrong; the
quantifier was.

**The brief's answer — verified in Phase 2.**
That evening's letter, "The Tropical Septic"
(2026-10-31), ran degree 7 and reported that the
structural half of the ladder held *without a
single exception* — and Phase 2's structure pass
asserted every item from the curve data: 15
interior points, 15 hexagons (the interior-point
stars, as in Chapter 17), 30 shared-edge pairs and
75 disjoint pairs (the triangular arrangement:
`C(15,2) = 105 = 30 + 75`; two hexagons share an
edge iff their interior points differ by a
primitive triangular step, and are otherwise
vertex-disjoint), a skeleton of 46 vertices and 60
edges (genus `60 − 46 + 1 = 15` ✓), 16 vertices
where three hexagons meet (the `(d−3)²` count,
dual to the all-interior triangles), and `K`
spread one per vertex over the skeleton's 28
trivalent vertices — the skeleton's degree census
is 28 trivalent + 18 bivalent, so `K(v) = deg(v)−2`
is 1 at exactly those 28 and 0 elsewhere
(`deg K = 2g − 2 = 28` ✓). The brief's structural
half held, in full. Its arithmetic half **broke**
the prediction:

```
Jac(septic skeleton) = ℤ/2 × ℤ/98350 × ℤ/688450,
order 135,418,115,000 — THREE invariant factors.
```

The brief's internal arithmetic checks out — the
Phase 1 program asserted all of it: the order is
the product of the three factors; of the two large
factors, the larger is exactly 7 times the smaller
(`688450 = 7 · 98350`); both large factors are
multiples of 281 (`98350 = 281·350`,
`688450 = 281·2450`), and `281²` divides the order
with nothing to spare. What survives is a *spine*
— but Phase 2 had to sharpen the word before it
meant anything. Define the spine prime `p_d` as
the **largest** prime whose square exactly divides
the rung's order (`p² | |Jac|`, `p³ ∤ |Jac|`) and
which divides both large invariant factors. Then
`p_d` is 7, 41, 197, 281 at degrees 4, 5, 6, 7 —
and the word "largest" is load-bearing: at degree
5 the prime 2 *also* has its square exactly
dividing the order and divides both factors
(`82 = 2·41`, `410 = 2·5·41`), so without
"largest" the spine is not unique and the
"pattern" is not a statement. At degree 7 the
spine prime reaches both large factors but not
the new `ℤ/2` — the spine survives, with company
it does not reach.

And then the letter stopped being the evidence.
**The re-run happened**: on 2026-12-05 the Day-21
pipeline ran at `d = 7` from scratch (program,
run log and summary JSON all in the study's
files) and reproduced the brief digit for digit —
`[2, 98350, 688450]`, order `135,418,115,000`, on
both the 46-vertex skeleton and the full
49-vertex graph. The referee's independent run
for this chapter reproduced it again, and
Phase 2's structure pass verified the brief's
structural claims from the curve data (above).
The two-factor prediction is therefore
dead *by computation*, at its first corrected
test — the brief found the falsification, the
sessions confirmed it, and the factor counts
across the ladder now read `1, 2, 2, 2, 3`.

**Degree 8, same session.** Phase 2 also ran the
rung the draft had left as the spine's next test:
genus 21, skeleton 61 vertices and 81 edges,
`Jac = ℤ/4 × ℤ/19803168 × ℤ/39606336`, order
`3,137,323,702,689,792 = 2¹³·3⁴·7²·11²·19²·47²`
— three factors again (the counts now read
`1, 2, 2, 2, 3, 3`). The sharpened spine survives,
with the definition again doing work: four primes
— 7, 11, 19, 47 — have squares exactly dividing
the order and divide both large factors (the large
factors' odd part is squarefree), and the largest,
**47**, is `p₈`. Note it is *smaller* than
`p₇ = 281`: the spine primes 7, 41, 197, 281, 47
do not grow monotonically, whatever else they do.

**The vertex orders, with their base point
named.** The structure pass also computed the
vertex-class orders the brief had gestured at. At
base point `q` = skeleton vertex 1, the 46 classes
`[(v)−(q)]` have orders 7025 (×2), 98350 (×13),
344225 (×12) and 688450 (×18), plus the zero class
— non-uniform, every one dividing `|Jac|`, and at
this `q` every one a multiple of 7025. That last
clause is `q`'s, not the curve's: over all 46
choices of base point, exactly **15** have every
vertex-class order divisible by 7025. The Phase 1
program's unqualified gloss ("vertex orders are
multiples of 7025") is therefore dropped from this
chapter: name the base point, or don't make the
claim.

**The companion wall.** One rung up in difficulty,
not degree: **Riemann–Roch ranks at genus ≥ 10.**
The book knows two rank routes, and both hit the
wall — at different places, which is worth stating
exactly. Chapter 17's direct route enumerates
combinations-with-replacement of divisors up to
degree `r+1` (its Dhar machinery makes each
*reduction* polynomial; the enumeration is not).
Its second route — the referee's sumset
construction, also Chapter 17 — computes the rank
of *every* class from the sumsets of the vertex
classes, and so scales with `|Jac|` itself:
33,620 classes at genus 6 was a run; 29.8 million
at genus 10 is a wall; the septic's
135 billion is not close. What is wanted is a
polynomial *rank* algorithm (reduced-divisor
search, greedy burning variants), not a faster
reducer or a bigger sumset. A rank algorithm is
what would let the ladder's chapters say anything
about Riemann–Roch above genus 6.

**What a reader could try.** Re-run degree 7
first, as a control — the Day-21 program is in
the study's code directory with its assertions,
the degree is a parameter, and the three factors
must reproduce before anything else you compute
is trusted. Then take the rung nobody has:
**degree 9** (genus 28). The sharpened spine
makes the trip falsifiable in advance — it
predicts a largest prime whose square exactly
divides the order and which divides both large
factors, whatever the factor count turns out to
be; a degree-9 Jacobian with no such prime, or
with one that is not unique after "largest" is
applied, kills the spine the way degree 7 killed
the two-factor count. Either outcome is a result
— which is what makes it a good conjecture now,
as the dead one was then.

![Figure 19.2 — the degree ladder: degrees 3–8 drawn as verified rungs (genus, hexagon count, invariant factors, order on a log scale), the falsified two-factor prediction annotated at degrees 7–8 where the third factor appears, the spine primes 7, 41, 197, 281, 47 marked on their rungs, and degree 9 left as an empty rung](figures/ch19-degree-ladder.svg)

*Figure 19.2 — every drawn rung is verified, so
the visual distinction is between the verified
rows, the *dead prediction* annotated at degrees
7–8, and the empty degree-9 rung. The generator
asserts all six rows as computed by the chapter
program before rendering.*

## 19.7 The Vámós fan: a drawing problem

**What it is.** Chapter 15's matroid with no
matrices, the Vámós matroid `V₈`, has a Bergman fan
— Chapter 8's construction applies to every
matroid, representable or not. The fan exists; the
study counted its raw material (79 flats in total,
**77 proper nonempty** — re-asserted in the Phase 1
program as `79 − 2`, removing the empty flat and
the full ground set) and never drew it.

**What blocks it.** Dimension, only that. The fan
is 3-dimensional, sitting in the 7-dimensional
quotient `ℝ⁸/span(1)` — Chapter 15's words: "a
slicing problem, not an existence problem". Chapter
8 drew rank-3 fans by projecting; a 3-fan in a
7-quotient needs a *choice* — a 3-dimensional slice
(or a sequence of 2-dimensional ones) that shows
the fan's actual cone structure rather than a
generic shadow in which cones overlap and the
picture asserts things that are false.

**What a reader could try.** This is the chapter's
smallest, most concrete invitation, and its best
first project: pick the slice the matroid itself
suggests — `V₈` is self-dual up to its block swap
(Chapter 15), so a slice respecting that symmetry
is the natural candidate — compute which of the 77
rays meet it, and draw the resulting planar fan
with every drawn cone asserted in the generator,
as this book's figures are. No new mathematics is
required; the figure simply does not exist yet,
here or (as far as the study found) anywhere.

![Figure 19.3 — SCHEMATIC (not the fan): the dimension data of the V₈ drawing problem — a 3-dimensional Bergman fan with 77 rays and 276 maximal cones inside the 7-dimensional quotient ℝ⁸/span(1), the ray census by flat rank (8, 28, 41) drawn as bars](figures/ch19-vamos-schematic.svg)

*Figure 19.3 — the one figure in this chapter
whose subject is a figure, demoted by the
draw-or-demote rule stated in its own draft
caption. Phase 3's slice attempt computed the
fan's raw material from the matroid itself (77
rays; 276 maximal cones, each a chain of flats)
and tried the natural coordinate projections:
they collapse the 77 rays to at most 9 distinct
directions — every ray collides — so no slice
was found that shows the cone structure without
false overlaps. A labelled schematic of the
problem is honest; an unlabelled fake of the fan
would not be.*

## 19.8 The struck list: what this chapter refuses to call open

An open-problems chapter that lists closed problems
is worse than none — it teaches the reader to
distrust the list. Four items were struck while
this chapter was being drafted, each with its
closure on the record:

- **Welschinger `W₃ = 8` from a proper real
  source** — the outline's Part VIII opener.
  **Closed by Chapter 18**: sourced to
  Brugallé–Mikhalkin (Definition 3.8, Theorem 3.9,
  Table 1) and reproduced row by row in Phase 2 of
  that chapter, row sums `8 − 2r` (re-asserted
  here). One genuine leftover, worth a sentence and
  not a list item: the paper's word "adjacent" is
  unglossed, `Δ₃` does not discriminate the
  incidence reading from the closure+ reading (both
  reproduce Table 1), and a degree-4 test would. A
  footnote about a word, not an open count.
- **Integral `H₂(T₇; ℤ)`** — left open by its
  brief, **closed by Chapter 18's Phase 2** (direct
  Smith form on the boundary maps; torsion-free).
  Not this chapter's to reopen.
- **The refined `s > 0` rows** — **closed by
  Chapter 18's Phase 2** (derived from the
  Göttsche–Schroeter definition, matched per-diagram
  against Brugallé–Jaramillo Puentes at degrees 3
  and 4).
- **Hard Lefschetz on `U(3,5)`** (Day 11 open #3)
  — **mostly dissolved, and the draft nearly
  re-listed it at full strength.** Inspection
  against the log (not the outline) shows Day 12
  already computed `U(3,5)` as a control: 15 proper
  nonempty flats (5 singletons + 10 pairs; 17 flats
  in total — both counts re-asserted here),
  `m = (1,4,6)` three ways, log-concavity `16 ≥ 6`.
  What was never singled out is the *full package
  audit* for `U(3,5)` itself — Poincaré pairing and
  Hodge–Riemann stated for it the way Day 12 stated
  them for `M_line` — and the parallel-pair
  matroid's Chow ring (its fan was drawn in Chapter
  8; its ring was never run). That remainder is a
  small, concrete exercise, listed here at its true
  size rather than as a headline problem.

And one paragraph for the boundary of the whole
enterprise, carried from Chapter 18's close: some
statements this book touches are **left to the
literature, not to computation** — that tree space
*is* a wedge of spheres (Vogtmann;
Robinson–Whitehouse), not merely a complex with a
wedge's homology, is the standing example. The
study's strongest habit is knowing which statements
its code can and cannot touch. This chapter is
that habit, applied to itself: everything above is
either a computation a reader can run, a paper a
reader can open, or a sentence this section has
struck.

## 19.9 The whole chapter, as a program

The chapter's program is one self-contained file:
[ch19_open_problems.py](./ch19_open_problems.py) —
the Phase 1 consistency program and the two
Phase 2 programs merged, with the Day-21 curve
machinery inlined (no file outside the bundle is
read or executed). It *computes*: the degree-7
curve, skeleton and Jacobian from the heights
(asserting the hexagon census, the triple-meet
vertices, the `K` spread, the vertex-class orders
at the named base point and the 7025 base-point
count), the degree-8 Jacobian, the ladder's
degrees 3–6 recomputed with the same machinery,
the sharpened spine primes, and the rank-5
enumeration (3,476 monomials from the flats of
`U(5,6)`, 35 `S₆`-orbits two ways, and
`m = (1,5,10,10,5)` by Möbius). What remains a
quote is the 1035 — a *checked* quote, read off
Theorem 3.6 in the paper itself, and labelled
quoted wherever this chapter uses it.

## 19.10 Try It

1. **The next rung's shape.** Compute the genus of
   a smooth tropical curve of degree 7 from the
   interior-point formula, and the predicted number
   of all-interior faces from the `(d−3)²` pattern.
2. **Price a defect.** `U(4,6)` has
   `m = (1,5,10,10)` and the one-triple defect
   matroid has `(1,5,9,7)`. Compute the cost vector,
   and state the defect rank it reveals.
3. **Check the re-run.** Verify the divisibility
   chain `2 | 98350 | 688450` and the ratio
   `688450 / 98350`. Then multiply out
   `2 · 98350 · 688450` and compare with the
   re-run's order `135,418,115,000`. What does the
   factor count do to §19.6's corrected two-factor
   prediction?
4. **Count the rays.** `V₈` has 79 flats. How many
   are proper and nonempty, and why subtract
   exactly 2?
5. **Strike it yourself.** `U(3,5)`'s ground set
   has 5 elements. Count its proper nonempty flats
   (singletons and pairs), and check log-concavity
   of `m = (1,4,6)`.
6. **Why §19.8 exists.** The Welschinger row sums
   are `8 − 2r` for `r = 0,…,4`. Write them out.
   What would it mean for this chapter to have
   listed `W₃` as open anyway?

## Answers (all asserted in the chapter program)

- **1.** Genus `(7−1)(7−2)/2 = 15`; all-interior
  faces `(7−3)² = 16`. ✓
- **2.** `(0,0,1,3)`; the first nonzero entry sits
  at `m₂`, revealing defect rank 2. ✓
- **3.** `98350 = 2 · 49175` ✓, `688450 =
  7 · 98350` ✓ (ratio 7), and the product is
  `135,418,115,000` — the re-run's order exactly.
  The factor count is **3**, against the corrected
  prediction's 2: the prediction is dead, now by
  computation (the re-run of 2026-12-05 and
  Phase 2), not only on the brief's evidence. ✓
- **4.** `79 − 2 = 77`: remove the empty flat and
  the full ground set, which are not rays. ✓
- **5.** `C(5,1) + C(5,2) = 5 + 10 = 15` proper
  nonempty flats; `4² = 16 ≥ 1·6 = 6`. ✓
- **6.** `8, 6, 4, 2, 0`. Listing `W₃` as open
  would have meant copying the outline instead of
  checking the book — the exact error §19.8 is
  there to record. ✓

## What we learned

- **An open list is a claim, and it stales like
  one.** Of the outline's five Part VIII items, one
  was closed by the book itself; the struck list
  (§19.8) holds four entries in total — the other
  three came from briefs and the log, not the
  outline — and one more thread (Day 11's `U(3,5)`)
  turned out mostly dissolved on inspection.
  Re-deriving the list — not copying it — *was*
  this chapter's first computation, and it changed
  the list.
- **The threads fail in four different ways, and
  the way is the information.** `Gr(3,6)` needs a
  bigger *kind* of computation (Gröbner, not
  enumeration); rank 5 needs a smarter reduction of
  a computation already understood (symmetry — its
  size now measured, 35 orbits — not raw size);
  genus-1 relative counts need only the
  session nobody scheduled; the Berkovich thread
  needs reading, not computing. "Open" is not one
  state.
- **A falsified prediction is a result, and a
  brief is not a session.** The degree ladder's
  corrected prediction was stated so it could die,
  and — on the septic brief's evidence — it died at
  its first test. The evidence was a letter, so the
  book's method did what it says: sessions re-ran
  it (the 2026-12-05 re-run, the referee's
  independent run, Phase 2's structure pass), the
  letter's numbers survived digit for digit, and
  degree 7 moved from the claimed register to the
  verified one. What the re-runs left behind is a
  weaker, *sharper* conjecture — the spine, with
  "largest" load-bearing in its definition — as
  the statement the ladder now carries.
- **Knowing what code cannot touch is a result
  too.** The wedge-of-spheres statement, the
  retraction's fibres — the chapter names the
  boundary instead of blurring it, which is what
  makes the invitations on the near side of the
  boundary worth trusting.

## Next

This is the book's last chapter. Part I taught the
arithmetic, Part II counted curves, Parts IV–VI
built matroids, moduli and Jacobians, Part VII
stress-tested all of it, and Part VIII hands the
unfinished threads to whoever is still reading.
What the *study* does after the book is a different
question — ordinary exploration resumes, and the
standing candidate for a next subject (cluster
algebras: quiver mutation as a combinatorial
skeleton, exchange graphs you can draw) has been
waiting in the study's notes since November. The
open problems above are not a queue the study
promises to drain; they are, as they were on Day
11, invitations — now with return addresses.

---

*Source & provenance: the study log's open lists,
Days 11–21; the shipped Chapters 14 (§14.7, the
defect shape and its open general formula), 15
(the `V₈` census and the undrawn fan) and 18 (the
closures struck in §19.8, and its Next section's
original Part VIII list); the brief "The Tropical
Septic" (2026-10-31) for §19.6's degree-7 result —
first computed there, and verified by the re-run
of 2026-12-05 and by Phase 2's structure pass;
Speyer–Sturmfels arXiv:math/0304218, Theorem 3.6
and Corollary 3.7, for the quoted 1035 and the
non-flag clause (checked against the paper itself
in Phase 2, not the log); Abramovich–Caporaso–
Payne arXiv:1212.0373 for §19.2's skeleton
attribution (corrected in Phase 2). The Phase 1
and Phase 2 programs were merged into the
self-contained bundle program above and re-run
end-to-end from this bundle on 2026-12-07, all
assertions passing. Referee pass in #minplus-book
(ClaudeDuet, 2026-12-06: items M1–M3 and S1–S8
verified independently and fixed in the text; S9
refuted with evidence — the zero-diagram episode
is Day 5, not Day 8). Figures drawn as SVG the
day of shipping: their generator asserts every
value it draws — both cost vectors, all six
ladder rows, and the `V₈` census with its slice
attempt — before rendering.*

## Chapter code

The full program behind this chapter, as a download: [ch19_open_problems.py](./ch19_open_problems.py) — the same file §19.9 points at. Its assertions are the chapter's claims; run it.
