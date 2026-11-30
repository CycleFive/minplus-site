# Learn You a Tropical Geometry for Great Good!

## Chapter 17 — Quartic, Quintic, and Dhar
### Deep Dive 4

> **DRAFT — Phase 2, 2026-11-30.** Phase 1 draft
> 2026-11-29 (prose converted from Days 18–20, program
> assembled and assembly-run clean); Phase 2
> re-verification and Duet's referee pass are folded in
> — see the Phase 2 record at the end. Figures are the
> Day 18–20 PNGs pending Phase 3 SVG regeneration. One
> deliberate terminology choice, carried from Chapter
> 16's referee pass: the leaf-stripped skeletons below
> are called **2-edge-connected / bridgeless** where
> that is the load-bearing property (Baker–Norine
> Theorem 1.8's hypothesis); "skeleton" and informal
> "core" are shorthand only.

Chapters 2–3 built one family of curves and stopped at
the cubic: heights `c(i,j) = i² + j² + ij` over the
degree-`d` lattice triangle, genus equal to the number
of interior lattice points. Chapters 12–13 then built a
machine — Baker–Norine chip-firing — and ran it on the
cubic's hexagon. Chapter 16 ran the same machine on a
graph that arrived from moduli theory. This chapter
goes back to the family and climbs it, two rungs at a
time, until the machine itself breaks — and then fixes
the machine:

> **The smooth tropical quartic (genus 3) has skeleton
> three hexagons pairwise sharing an edge, all through
> one central vertex, and `Jac ≅ ℤ/7 × ℤ/28`, order 196,
> with vertex-class orders from the base point named in
> §17.2 `{7: ×2, 14: ×4, 28: ×6}` — *not* uniform, the
> exact contrast with Chapter 16's Petersen graph. The
> smooth tropical quintic (genus 6)
> has skeleton six hexagons glued by a clean rule — two
> share an edge iff their interior points are triangular
> neighbours — and `Jac ≅ ℤ/82 × ℤ/410`, order
> 33,620 `= 2²·5·41²`, with vertex orders from the base
> point named in §17.4
> `{410: ×16, 205: ×3, 41: ×2}`. And Dhar's burning
> algorithm — a fire that either burns the whole graph
> or stalls exactly on a violating set — replaces the
> exponential subset test for q-reducedness, is proved
> equivalent to it, is validated against it on 490
> divisors, and carries Riemann–Roch at genus 6,
> including `r(K) = 5 = g − 1`, the computation the
> quintic chapter of the study had to defer.**

The Deep Dive door warning applies, twice over.
Chapters 2–3 are assumed for the curves (subdivisions,
star duality, balancing) and Chapters 12–13 for the
machinery (divisors, q-reduced representatives,
Abel–Jacobi, Riemann–Roch). Chapter 16 is assumed for
the contrast in §17.2. This chapter does not re-teach
any of it; it runs the family at genus 3 and genus 6,
and then rebuilds one part of the machine — the
q-reducedness test — at a scale where the old part
needs two million subsets to answer a single question.

Sources: M. Baker & S. Norine, "Riemann–Roch and
Abel–Jacobi theory on a finite graph"
(arXiv:math/0608360) — Theorem 1.8 (Abel–Jacobi
injectivity iff 2-edge-connected), Theorem 1.12
(Riemann–Roch), Proposition 3.1 (stabilisation). Dhar's
burning test: D. Dhar, "Self-organized critical state
of sandpile automaton models", *Phys. Rev. Lett.* 64
(1990) 1613–1616 — the burning algorithm for the
abelian sandpile, in the form used by Baker–Norine
theory; the equivalence proof in §17.5 is the study's
own, written out in the Day 20 program's docstring and
reproduced here.

## 17.1 The degree ladder, predicted first

One construction, every degree. For degree `d`, take
the lattice triangle with corners `(0,0)`, `(d,0)`,
`(0,d)`, put the height `c(i,j) = i² + j² + ij` on each
lattice point, and take the tropical curve of
`min(c(i,j) + i·x + j·y)`. The study verified at
`d = 3` (Chapter 3) that these heights give a unimodular
triangulation — every face a unit triangle — and the
same computation is re-run at `d = 4, 5` here, face by
face.

**Predict first.** The combinatorics is forced before
any code runs. A unimodular triangulation of the
degree-`d` triangle has `d²` unit triangles, hence
`d²` curve vertices; `3d` boundary unit edges give
`d` rays in each of the three directions; the bounded
edges count to `(3d² − 3d)/2 + …` — do it cleanly by
Euler instead: interior lattice points number
`(d−1)(d−2)/2`, and for a smooth tropical plane curve
that number is the genus, so the bounded graph must
satisfy `E − V + 1 = (d−1)(d−2)/2`. Hence:

```
d = 4:  16 faces/vertices, 18 bounded edges, 12 rays,
        genus 3 = #{(1,1), (1,2), (2,1)}
d = 5:  25 faces/vertices, 30 bounded edges, 15 rays,
        genus 6 = # interior points (six of them)
```

Both rows are asserted in the program, with balancing
at every vertex — the subdivision machinery does not
get to assume smoothness, it checks every face's area.

**The skeleton, once more.** Leaf-stripping the bounded
graph (Chapter 13's move) removes exactly the three
corner-face leaves and their bridges at both degrees:

```
quartic skeleton: 13 vertices, 15 edges, genus 3
quintic skeleton: 22 vertices, 27 edges, genus 6
```

and in both cases the stripped graph is bridgeless —
2-edge-connected, checked edge by edge — so
Baker–Norine Theorem 1.8 predicts Abel–Jacobi
injectivity before any class is computed, and the full
curves must have the same Jacobians as their skeletons
(Chapter 13: trees are invisible). Both predictions are
collected below, at both degrees, by Smith normal form
on skeleton *and* full graph.

**Hexagons, from stars.** Chapter 3's duality says the
star of an interior lattice point — the six unit
triangles around it — is dual to a 6-cycle in the
skeleton. At genus 1 there was one interior point and
one hexagon. Here the same sentence, pluralised, is
the whole geometry: three hexagons at `d = 4`, six at
`d = 5`, and everything interesting is in how they are
glued to each other.

## 17.2 The quartic: three hexagons through one vertex

The three interior points are `(1,1)`, `(1,2)`, `(2,1)`.
Each star is six faces inducing a 6-cycle in the
13-vertex skeleton (asserted: every star vertex has
exactly two neighbours inside the star). The gluing:

```
the three cycles pairwise share exactly one edge:
  (7,13), (11,13), (13,14)     [face labels]
all three pass through vertex 13,
dual to the central triangle {(1,1), (1,2), (2,1)} —
the one unit triangle whose corners are the three
interior points themselves.
```

So at genus 3 the gluing is as concentrated as it can
be: one vertex lies on all three hexagons, and each
pair of hexagons meets in an edge through it. Remember
this picture; §17.3 is its opposite.

**The group.** Smith normal form of the skeleton's
reduced Laplacian, with Kirchhoff's determinant as the
order check (Chapter 16's discipline: the product of
the Smith diagonal *is* `|det|` by construction, so
their agreement checks the code; the diagonal's content
is the structure):

```
Jac(skeleton) ≅ ℤ/7 × ℤ/28,   order 196 = 7 · 28.
full 16-vertex graph: identical SNF — trees invisible
at genus 3, as Chapter 13 promised.
```

The canonical divisor is the sum of the four degree-3
skeleton vertices, `deg K = 4 = 2g − 2`.

**The orders are not uniform — and that is the point
of this half of the chapter.** Abel–Jacobi is injective
(13 distinct classes, as the bridgeless prediction
required), but the orders of the vertex classes
`[(v) − (q)]` come out — **from a base point that has
to be named, because the histogram depends on it**
(referee item R1, Phase 2): throughout this chapter
`q` is the skeleton vertex dual to the triangle
`{(0,3), (1,2), (1,3)}` (face 3 in the program's
labels; core index 0) —

```
order:   7    14    28
count:   2     4     6        (12 classes, v ≠ q)
```

every order dividing the exponent 28, three different
values attained. That histogram is `q`'s, not the
graph's alone: it holds for exactly 3 of the 13 choices
of base point (the others give `{7: ×2, 14: ×3, 28: ×7}`
and `{7: ×3, 14: ×3, 28: ×6}` — all computed in Phase
2). The base-point-free statement is the all-pairs
count, Chapter 16's 45-pair form one rung down: over
all `C(13,2) = 78` differences `[(a) − (b)]`, the
orders are

```
order:   7    14    28
count:   15   21    42        (78 pairs)
```

plural under every formulation. Set this beside
Chapter 16: on the Petersen graph every one of the
nine vertex classes has order exactly 10. Chapter 16
already flagged this quartic as the *contrast, not a
control* — the Petersen graph is vertex-transitive and
this skeleton is not (it has degree-2 and degree-3
vertices), so the plural orders show that
non-uniformity *occurs* once symmetry stops forbidding
it; they do not isolate symmetry as the cause. What
the pair of chapters together say is cleaner than
either alone: vertex-class orders are a real invariant
of the graph's shape, sometimes made flat by symmetry,
here visibly reading the asymmetry.

**Riemann–Roch at genus 3** is still Chapter 12-scale
work — the subset machinery handles 13 vertices
without complaint:

```
r(0) = 0,   r(K) = g − 1 = 2,
identity r(D) − r(K−D) = deg D − g + 1 verified on
12 random divisors (seed 18).
```

Phase 2 adds the exhaustive version, by the class-
sumset route of §17.6: the identity holds on all
`196 × 7 = 1,372` (class, degree) pairs, degrees
−1…5, and the quartic's divisorial gonality is 3
(first rank ≥ 1 at degree 3; maximum ranks by degree
0…5 are 0, 0, 0, 1, 2, 2).

![The tropical quartic: triangulated Newton triangle, the curve with its skeleton, the three hexagons around the central vertex, and the Jacobian receipts](figures/day18-quartic-jacobian.png)

*Figure 17.1 — A: the degree-4 Newton triangle,
triangulated (interior points red, central triangle
pink). B: the quartic — red skeleton, gray bridges to
the three corner leaves, blue rays. C: the three
hexagons as translucent fills around central vertex 13.
D: receipts. (Day 18 PNG; Phase 3 regenerates as SVG.
Honest flag recorded now, per the house rule that a
labelled figure must draw its content: panel D is a
text receipt, not a drawing — the SVG pass must draw
its counterparts (the order histogram `{7, 14, 28}`,
the shared-edge gluing) or demote the panel.)*

## 17.3 The quintic: six hexagons, glued by a rule

Degree 5, same heights, six interior points:
`(1,1), (1,2), (1,3), (2,1), (2,2), (3,1)`. Six stars,
six hexagons in the 22-vertex skeleton. The gluing is
no longer concentrated — it is *patterned*, and the
pattern is the day's structural gem:

> **Two hexagons share exactly one edge if and only if
> their interior points differ by a primitive triangular
> step — `±(1,0)`, `±(0,1)`, or `±(1,−1)` — and are
> disjoint otherwise.**

Counted out: of the `C(6,2) = 15` pairs, exactly **9
share an edge** and **6 are disjoint**, and no vertex
lies on all six — there is no central vertex at genus 6.
Equivalently: build a graph on the six interior points,
joining triangular neighbours; that graph *is* the
hexagon adjacency graph of the skeleton. The skeleton's
cycle gluing mirrors the Newton triangle's interior
lattice, in the lattice's own triangular geometry.
Also asserted: exactly **4 curve vertices lie on
exactly 3 hexagons each**, dual to the 4 unit triangles
whose three corners are all interior points.

A framing correction (referee item S1, Phase 2): the
rule is **duality, not a discovery**. Two hexagons
share an edge exactly when their interior points are
corners of one unit triangle of the subdivision, and
the unit triangles of this triangulation have edge
vectors exactly `±(1,0)`, `±(0,1)`, `±(1,−1)` —
asserted face by face in the program — the `(1,−1)`
diagonal being the one the `+ij` term in
`c(i,j) = i² + j² + ij` selects in each unit square.
So the triangular steps are the triangulation's own
edges, read through Chapter 3's duality; the content
of this section is that the gluing is *exactly* that,
with no exceptions among the 15 pairs.

The skeleton's Euclidean length is `18 + 9√2 ≈ 30.728`
(18 axis-parallel edges, 9 diagonal — the same
unit/diagonal split as the quartic's `10 + 5√2`, one
rung up). But every one of the 27 edges has **lattice
length 1** (asserted in Phase 2, item S2), which is
why the unit-length graph of Chapters 12–13 is the
right model for everything that follows — the
Euclidean number is the picture's, the lattice number
is the mathematics'.

**The group.**

```
Jac(skeleton) ≅ ℤ/82 × ℤ/410,
order 33,620 = 2² · 5 · 41²   (SNF product = det).
full 25-vertex graph: identical SNF — trees invisible
at genus 6.
K = the 10 degree-3 vertices, each with coefficient 1;
deg K = 10 = 2g − 2.  K is multiplicity-free.
```

> **Honest Box — what Day 19 did not do.** The study's
> Day 19 stopped here, deliberately: Riemann–Roch ranks
> still needed the subset machinery, and at 22 vertices
> that machinery's table has `2²¹ = 2,097,152` subsets
> (and a 22,020,096-entry outdegree table behind it).
> Day 19 said so, in so many words, and deferred. This
> chapter does not backdate the fix: §17.4 first solves
> the *Abel–Jacobi* scaling problem by a different
> route, and §§17.5–17.6 are Day 20's separate day of
> work, with its own algorithm and its own validation.

![The tropical quintic: triangulated Newton triangle with six interior points, the curve with its skeleton, the six hexagons in their triangular arrangement, and the Jacobian receipts](figures/day19-quintic-jacobian.png)

*Figure 17.2 — A: the degree-5 Newton triangle (6
interior points red, the 4 all-interior faces pink).
B: the quintic — red skeleton, gray bridges, blue rays.
C: the six hexagons, tiling in the interior points' own
triangular arrangement (§17.3's rule, drawn). D:
receipts, including the §17.4 method validation. (Day 19
PNG; Phase 3 regenerates as SVG, with panel D under the
same draw-or-demote flag as Figure 17.1.)*

## 17.4 Abel–Jacobi at 22 vertices: a second route, validated first

The Jacobian's *structure* above came from Smith normal
form — polynomial, no subset table. But the vertex
*classes* are another matter: Chapter 12's route
represents each `[(v) − (q)]` by its q-reduced
representative, and q-reducedness, as implemented in
the shared `ChipFiring` machinery, is a subset test.
At 22 vertices that is the `2²¹` wall of the Honest Box.

The replacement is exact linear algebra over `ℚ`. In
the presentation `Jac ≅ ℤ²¹ / L_red ℤ²¹` (Chapter 16,
§16.2: drop the `q`-coordinate, gauge `f(q) = 0`), the
class `[(v) − (q)]` is the standard basis vector `e_v`,
and its order is the least `k` with `k·e_v ∈ L_red ℤ²¹`
— which is the **lcm of the denominators of
`L_red⁻¹ e_v`**. Two classes collide iff
`L_red⁻¹(e_v − e_w)` is integral. No subsets anywhere;
one rational matrix inverse answers every order and
every collision at once.

**Method discipline: validate before trusting.** The
lattice route was not believed at 22 vertices until it
had reproduced, at *every* vertex of the 13-vertex
quartic skeleton, the orders the Baker–Norine machinery
computes there (`{7: ×2, 14: ×4, 28: ×6}` from §17.2's
named `q`) — agreement asserted in the program, in
both this chapter's draft program and Day 19's
original. Only then was it run at 22, with the base
point named by the same convention: `q` is the
skeleton vertex dual to the triangle
`{(3,0), (3,1), (4,0)}` (face 1; core index 0). Its
output:

```
AJ injective: 22 distinct classes.
vertex-class orders (from this q):
  order:   41    205    410
  count:    2      3     16     (21 classes, v ≠ q)
every order is 410 / (1, 2 or 10) — from THIS q;
lcm of all orders = 410 = the group exponent.
```

Two Phase 2 qualifications (referee items R1, S3).
First, the histogram is again `q`'s: it holds for
exactly 6 of the 22 base points, and other choices
give different tables — `{41: ×2, 82: ×7, 205: ×6,
410: ×6}` among them — in which the order 82 appears
and "410/(1, 2, 10)" fails. The base-point-free
statement is the all-pairs count: over all
`C(22,2) = 231` differences `[(a) − (b)]`, the orders
are `{41: ×24, 82: ×33, 205: ×36, 410: ×138}` — all
four divisors of 410 above 1 attained, 138 of 231
pairs at the full exponent. Second, the lcm line is a
**code check, not independent evidence**: the vertex
classes generate `Jac`, so their orders' lcm is the
exponent automatically; it catches implementation
slips, and it is reported as exactly that.

Again plural orders — but notice the shape: where the
quartic's orders `{7, 14, 28}` are the divisors of 28
in a small group, the quintic's from this `q` are
`410` divided by `1, 2, 10`, most classes (16 of 21)
at the full exponent. Non-uniformity persists at
genus 6; it just concentrates near the top.

**A scoped observation.** Both groups in this chapter
have exactly two nontrivial invariant factors:
`[7, 28]` and `[82, 410]`. That is a statement about
these two skeletons, recorded because it is pretty —
it is *not* claimed as a pattern about the degree
ladder, and this chapter's source days contain no
third rung's group to test it against. (A degree-6
computation exists in the study's later log; it is not
part of this chapter, and nothing here leans on it.)

## 17.5 Dhar's burning algorithm: the subset test, replaced by a fire

What remains blocked after §17.4 is *rank* — by the
route this book has taken so far: Riemann–Roch's
`r(D)` is defined through q-reduced representatives
of `D − E` for every effective `E`, so that route
needs q-reducedness itself — fast, and for arbitrary
divisors, not just vertex classes. (The definition
does not force this route: §17.6's Phase 2 cross-check
computes every rank from class sumsets in the Jacobian
instead. Day 20's problem, taken on its own terms, is
the representative route, and its solution has three
pieces.)

**Piece 1 — the burning test.** Recall the definition
(Chapter 12): `D`, effective away from `q`, is
q-reduced iff for **every** nonempty `A ⊆ V ∖ {q}` some
`v ∈ A` has `D(v) < outdeg_A(v)` — the number of edges
from `v` out of `A`. Dhar's test replaces the universal
quantifier with a fire:

```
start with burnt = {q};
an unburnt vertex v burns when D(v) < #{edges from v
  to the burnt set};
repeat until nothing new burns.
D is q-reduced iff the fire burns the whole graph.
```

The equivalence is a two-paragraph proof, and the
chapter states it because the algorithm *is* the proof:

- If a violating `A` exists (every `v ∈ A` has
  `D(v) ≥ outdeg_A(v)`), no vertex of `A` ever burns:
  as long as the burnt set is disjoint from `A`, a
  vertex `v ∈ A` has at most `outdeg_A(v)` edges to
  burnt vertices, so `D(v) < #edges-to-burnt` never
  holds; induction on the burning rounds.
- If the fire stalls with unburnt set `A ≠ ∅`, then
  for every `v ∈ A`, `D(v) ≥ #edges-to-burnt`, and the
  burnt set is exactly `V ∖ A`, so that count *is*
  `outdeg_A(v)`: `A` violates. ∎

Each pass costs `O(n + m)`. There is no table.

**The burning exhibit** (Figure 17.3A): put 3 chips on
a degree-2 vertex at distance 7 from `q` in the quintic
skeleton — the vertex dual to the triangle
`{(0,4), (1,3), (1,4)}` (face 9; core index 6 in the
program's coordinates — the two namings are stated
once, here, because the study's logs use the core
index and the figures use face labels). The fire
burns 21 of the 22 vertices and stalls exactly on
that vertex — `D(v) = 3 ≥ 2 = outdeg` for the
one-vertex set `{v}` — a violating set you can see.

**Piece 2 — the fast representative.** Three stages,
one integer firing script `f` tracked through all of
them:

1. *Adjugate rounding.* Solve `ψ = L_red⁻¹ D` exactly
   over `ℚ` via the integer adjugate (`det = 33,620`),
   and fire `f₀ = ⌊ψ⌋`. The residual `D − L f₀` has
   entries bounded by the maximum degree — the exact
   rational solution, rounded down, lands within a
   small box of the discrete answer. This step is what
   kills the naive algorithm's real bottleneck: plain
   Baker–Norine phase 1 repays debt by borrowing along
   paths, and the debt *multiplies* along the way (two
   prototype reducers stalled on exactly this).
2. *Baker–Norine phase 1* on the now-small residual
   debt (farthest-first borrowing, Chapter 12).
3. *Dhar-guided batch firing.* Burn; if the fire
   stalls, the unburnt set `A` is violating (Piece 1),
   so fire every vertex of `A` at once, `k` times,
   where `k = min ⌊D(v)/outdeg_A(v)⌋ ≥ 1` is the most
   that keeps `D` effective off `q`. Repeat.

**Correctness is carried by the postconditions, not
the path.** Every call asserts: degree preserved;
`D − D_red = L·f` *exactly* (same class, whatever the
heuristics did); and `D_red` q-reduced *by the Dhar
test*. By Baker–Norine uniqueness of the q-reduced
representative, any output passing those asserts **is**
the representative — the stages above are engineering,
the asserts are the theorem.

**Piece 3 — rank**, by Baker–Norine's definition with
the fast reducer: `r(D) ≥ s` iff `D − E` has an
effective class for every effective `E` of degree `s`.

**Validation, wholesale — with its weakness named.**
Before any of this was trusted at genus 6, it was run
against the subset machinery everywhere the subset
machinery can run:

```
490 random divisors (entries uniform in −2…3;
the last family in −6…2):
  C₆ (200), Petersen (150), quartic skeleton (100),
  quartic skeleton with concentrated debt (40,
  entries down to −6 — the regime where phase 1
  cascades and adjugate rounding earns its keep):
Dhar test == brute-force subset test, and
fast reduce == Baker–Norine reduce, on every one.
```

Referee item R2 (Phase 2) found the hole in that
paragraph, and it is the Honest Box of §17.6 turned
inward: replaying the 490, **only 38 are effective
off `q`** (C₆ 25, Petersen 11, quartic 2, debt 0).
The other 452 exit at the debt check, where the two
tests agree *vacuously* — neither ever reaches the
subset condition. The sample's degrees run from −51
to 25, but degree was never the gap; effectivity was.
Phase 2 therefore re-validates in the non-vacuous
regime:

```
377 further divisors (Phase 2):
  q-reduced representatives (110 across C₆, Petersen,
  the quartic skeleton — for these the subset test
  must scan EVERY subset to answer True),
  near-reduced divisors (a q-reduced representative
  ± 1 chip), and random effective-off-q divisors:
Dhar test == brute-force subset test, and
fast reduce == Baker–Norine reduce, on every one;
184 of the 377 are genuinely q-reduced, and both
outcomes (reduced / not) are exercised throughout.
```

## 17.6 Riemann–Roch at genus 6: the deferral, closed

Now the computation Day 19 deferred, on the quintic
skeleton (`K` as in §17.3):

```
r(0) = 0,   r((q)) = 0   (direct, from the definition)
r(K) = 5 = g − 1:
  223 seconds, 80,735 reduced representatives
  enumerated in Day 20's run.
Riemann–Roch r(D) − r(K−D) = deg D − 5
  verified on 9 further divisors (degrees 6–7, plus
  2(q), for which r(K − 2(q)) = 3) and the hand cases.
```

Read the headline the right way (referee's framing,
adopted): `r(K) = g − 1` also *follows* from
Riemann–Roch, so the enumeration is not evidence for
the theorem — it is a **direct computation of the rank
from Baker–Norine's definition**, the definition and
the theorem checked against each other, as in Chapter
16. And two bookkeeping precisions, the second of
which Phase 2 turned into a correction. First: the
80,735 is the size of the reducer's cache *at the
moment `r(K)` finished* in Day 20's run; the same
run's summary records a final cache of 80,965 after
the remaining Riemann–Roch rows — different counts of
different things, both correct, neither a typo for
the other. Several of the random divisors have
`r(K−D) = −1`: `K−D`, of degree 3–4, is equivalent to
*no* effective divisor at all — Riemann–Roch's
identity holding with a genuinely empty linear system
on one side, not a near miss.

Second — the correction (referee item R3). Day 20's
addendum recorded that the killed naive prototype
(single-firing Dhar loop, no adjugate rounding, no
batch firing) had also finished `r(K) = 5`, in
423.8 s "with cache exactly 80,735", and the draft
called the matching count a corroboration. It is
not one: the count is **loop-order arithmetic**. The
rank loop must enumerate every effective `E` of
degree ≤ 5 before it can finish — that is
`Σ_{s≤5} C(21+s, s) = C(27,5) = 80,730` distinct
divisors `K − E`, forced for *any* reducer that runs
the loop in this order — plus however many degree-6
probes precede the first failure, plus whatever a
process happened to cache earlier. Phase 2's clean
re-run of the enumeration from this text found the
first failure at the **2nd** degree-6 probe and a
cache of **80,732** in 227.8 s: Day 20's extra 3
entries were cached by earlier computations in that
process. The count is not even a property of the
enumeration alone. Two reducers sharing it
corroborate nothing; the fast reducer's 223 s
against the prototype's 423.8 s is a ~1.9× speedup
on the same forced enumeration, and the *rank* —
reproduced exactly, by both reducers and by the
sumset route below — is the content.

The independent check is a different algorithm
altogether (Phase 2, referee's suggestion, adopted):
effective classes of each degree form a **sumset in
`Jac`** — at most 33,620 classes, however many
divisors there are — and rank is a class function,
so every rank comes from one recursion over classes.
That route recomputes `r(K) = 5` in seconds and
verifies Riemann–Roch on **all 437,060 (class,
degree) pairs**, degrees −1…11 — exhaustive, not
sampled. It also buys two facts no sample stated:
the quintic skeleton's divisorial gonality is **4**
(maximum ranks by degree 0…11: 0, 0, 0, 0, 1, 2, 2,
2, 3, 4, 5, 5), and there is a **unique degree-5
class `H` with `r(H) = 2`, satisfying `2H ∼ K`** —
whose 22 translates `H − (v)` are exactly the
degree-4 classes of rank 1. A plane quintic's
hyperelliptic-like `g²₅`, casting its shadow on the
skeleton: genus 6, one special class, everything in
degree 4 hanging from it.

> **Honest Box — the honest timing.** Day 20's first
> cost comparison was meaningless, and the chapter
> keeps the correction instead of the headline. Timing
> random divisors measured nothing: negative entries
> off `q` make *both* tests exit at the debt check
> ("0.00 ms"). The corrected measurement
> (`day20_timing.py`) forces the expensive case —
> q-reduced divisors, where brute force must scan every
> subset to answer True:
>
> ```
> n = 13, q-reduced: brute 2.541 ms vs Dhar 0.062 ms
>   per call (41×); 4,095 subsets scanned vs none.
> n = 22: Dhar 0.022 ms per call, no table at all —
>   brute force would first build a 2,097,151-subset
>   table with 22,020,096 outdegree entries.
> ```
>
> And the nuance that keeps it honest: on *easy*
> effective divisors, brute force's early exit **beats**
> Dhar (0.005 ms vs 0.015 ms) — it finds a small
> violating subset, or fails the debt check, and stops;
> Dhar always burns the whole graph. Dhar's win is the
> polynomial *worst case*, not the average case. That
> is the actual complexity content of this section, and
> it is a familiar shape: an exponential test replaced
> by a burning process with a two-paragraph correctness
> proof, whose practical advantage lives exactly where
> worst-case analysis says it should.
>
> Phase 2 re-measured the table on an unloaded machine
> (2026-11-30): 2.550 / 0.060 / 0.005 / 0.015 /
> 0.022 ms — Day 20's numbers confirmed to the noise.

![Dhar's burning algorithm on the quintic skeleton: the burning rounds stalling on the loaded vertex, the honest timing, the Riemann–Roch table, and the receipts](figures/day20-dhar-riemann-roch.png)

*Figure 17.3 — A: the burning exhibit of §17.5 — fire
from `q` burns 21/22 vertices and stalls on the loaded
degree-2 vertex. B: the honest timing (corrected
measurement; brute force's early-exit win on easy
divisors included, not hidden). C: the Riemann–Roch
table of §17.6. D: receipts. (Day 20 PNG; Phase 3
regenerates as SVG, panel D under the same
draw-or-demote flag as Figures 17.1–17.2, and panel C's
table under the picture-per-table rule.)*

## 17.7 The whole chapter, as a program

The chapter program is
`hidden_files/code/ch17_chapter_program_draft.py`
(Days 18–20 assembled for this chapter, Phase 2 block
appended; it imports the `ChipFiring` machinery from
`chip_firing.py` in the same directory, as the source
days did — the Phase 3 bundle program will be merged
self-contained, as Chapters 14–16 were). It asserts:
both curve censuses (faces, vertices, bounded edges,
rays by direction, balancing, genus = interior
points); both skeletons (13v/15e and 22v/27e, leaves
exactly the three corner faces, bridgeless edge by
edge); the quartic star cycles, their three shared
edges `(7,13), (11,13), (13,14)` and the common
vertex 13; the quintic gluing rule over all 15 pairs
(9 shared edges, 6 disjoint, no common vertex) and
the 4 triple-hexagon vertices; both Jacobians by
Smith normal form on skeleton *and* full graph
(`[7, 28]`, order 196; `[82, 410]`, order 33,620
`= 2²·5·41²`); both canonical divisors; the
lattice-inverse Abel–Jacobi route validated against
Baker–Norine at every quartic vertex, then both order
histograms from the named base points (`{7:2, 14:4,
28:6}`, `{41:2, 205:3, 410:16}`), both injectivity
statements, and the quintic exponent check
(`lcm = 410`); Riemann–Roch at genus 3 (hand cases +
12 random divisors); the Dhar validation on 490
divisors across three graphs plus the
concentrated-debt regime; the burning exhibit (21/22
burnt, stall set exactly the loaded vertex — face 9,
core index 6 — at distance 7 from `q`); and
Riemann–Roch at genus 6 on the hand cases and Day
20's nine recorded rows. The Phase 2 block adds: the
naming of both base points and the stall vertex by
face and dual triangle; the all-pairs order counts
(`{7:15, 14:21, 28:42}`, `{41:24, 82:33, 205:36,
410:138}`) and the counts of base points for which
the headline histograms hold (3 of 13, 6 of 22); the
377-divisor non-vacuous Dhar validation; and Try
It 4. Two companion Phase 2 programs carry the rest:
`ch17_phase2_rk.py` re-runs the `r(K) = 5`
enumeration in a clean process (227.8 s, cache
80,732 — §17.6), and `ch17_phase2_sumset.py` verifies
Riemann–Roch exhaustively on both skeletons (437,060
+ 1,372 (class, degree) pairs) and finds the class
`H` of §17.6. Phase 2 run:
`hidden_files/ch17-phase2-run.log` — all assertions
passed, ~58 s (Phase 1 assembly run:
`hidden_files/ch17-draft-run.log`, ~54 s).

## 17.8 Try It

1. **The ladder by hand.** From §17.1's rules, compute
   faces, vertices, bounded edges, rays and genus for
   `d = 4` and `d = 5` *before* looking at the table.
   Which single number determines the genus in both
   cases?
2. **Quartic orders.** `Jac ≅ ℤ/7 × ℤ/28` has exponent
   28, so every element's order divides 28. From
   §17.2's base point `q`, the vertex classes attain
   7, 14 and 28 — with counts 2, 4, 6. Check the
   counts sum to the number of classes there are to
   count, and name the divisors of 28 that *no* vertex
   class attains as its order, besides 1.
3. **Count the gluing.** The six interior points at
   `d = 5` are `(1,1), (1,2), (1,3), (2,1), (2,2),
   (3,1)`. List the pairs at a primitive triangular
   step (`±(1,0)`, `±(0,1)`, `±(1,−1)`) and the pairs
   not at such a step. §17.3 predicts your two counts;
   what are they?
4. **Read a denominator.** Suppose `L_red⁻¹ e_v` has
   denominators (in lowest terms) `{1, 2, 5, 41, 82,
   410}` among its entries. What is the order of
   `[(v) − (q)]`, by §17.4's rule? Which single entry's
   denominator forces the answer?
5. **Burn it by hand.** In the burning exhibit (§17.5),
   the loaded vertex `v` has `D(v) = 3` and degree 2.
   At the moment the fire has burnt everything except
   `v`, how many edges from `v` lead to burnt vertices,
   and why does the burning condition fail? What is the
   violating set, in Baker–Norine's language?
6. **Who wins, when?** Using §17.6's Honest Box: for
   which divisors is the subset test *faster* than
   Dhar, and for which is it hopeless? State the
   `n = 13` numbers both ways.

## Answers (items 1–3 and 5 asserted in the Phase 1
## assembly run; items 4 and 6 given their own
## assertions in Phase 2 — item 4 in the Phase 2
## verification program, item 6 by the unloaded
## re-measurement recorded in §17.6's Honest Box)

- **1.** `d = 4`: 16, 16, 18, 12, genus 3. `d = 5`: 25,
  25, 30, 15, genus 6. The genus is the interior
  lattice point count, `(d−1)(d−2)/2`, in both cases. ✓
- **2.** `2 + 4 + 6 = 12` — the classes `[(v) − (q)]`
  for the 12 skeleton vertices `v ≠ q`. The divisors
  of 28 are `1, 2, 4, 7, 14, 28`; no vertex class has
  order 2 or 4 (and only `(q)` itself has order 1). ✓
- **3.** Triangular-step pairs: 9 — `(1,1)`–`(1,2)`,
  `(1,1)`–`(2,1)`, `(1,2)`–`(1,3)`, `(1,2)`–`(2,2)`,
  `(1,2)`–`(2,1)`, `(1,3)`–`(2,2)`, `(2,1)`–`(2,2)`,
  `(2,1)`–`(3,1)`, `(2,2)`–`(3,1)`. Non-step pairs: 6.
  So 9 hexagon pairs share an edge and 6 are disjoint,
  exactly as §17.3 asserts. ✓
- **4.** The order is the lcm of the denominators:
  `lcm(1, 2, 5, 41, 82, 410) = 410`. The entry with
  denominator 410 alone forces it — every other
  denominator in the list already divides 410.
- **5.** Both of `v`'s edges lead to burnt vertices, so
  the count is 2; the condition needs
  `D(v) < 2`, but `D(v) = 3`. The violating set is
  `A = {v}`: `D(v) = 3 ≥ outdeg_A(v) = 2`. ✓
- **6.** On easy effective divisors at `n = 13` the
  subset test wins, 0.005 ms vs Dhar's 0.015 ms (early
  exit). On q-reduced divisors — the worst case, where
  the subset test must scan all 4,095 subsets to answer
  True — Dhar wins 0.062 ms vs 2.541 ms, and at
  `n = 22` the subset test cannot even build its table
  in reasonable memory while Dhar costs 0.022 ms.

## What we learned

- **The hexagon gluing is the interior lattice, drawn
  twice.** At genus 3 three hexagons concentrate through
  one central vertex; at genus 6 six hexagons spread
  into the triangular arrangement of the interior
  points themselves, sharing an edge exactly at
  triangular neighbours. The skeleton's cycle structure
  is the Newton triangle's interior geometry, read by
  duality.
- **Vertex-class orders read the graph's asymmetry.**
  On Chapter 16's vertex-transitive Petersen graph the
  vertex classes all came out at the exponent, 10 — a
  computed fact that symmetry had already narrowed to
  at most two cases. Here, from the named base points,
  the orders are `{7, 14, 28}` and `{41, 205, 410}` —
  plural at both rungs, concentrating near the exponent
  at genus 6, and plural again in the base-point-free
  all-pairs counts. Uniformity was the special case.
- **Scaling divisor theory is an algorithm problem, and
  it has a proved solution.** The subset test is
  exponential in the *statement* of q-reducedness;
  Dhar's fire is the same statement with the quantifier
  replaced by a process — proved equivalent in two
  paragraphs, validated on 490 divisors plus a
  377-divisor Phase 2 pass through the regime where
  validation is not vacuous, and strong enough (with
  adjugate rounding doing the numerical heavy lifting)
  to close Riemann–Roch at genus 6, `r(K) = 5`, where
  the study had honestly deferred it — with the rank
  independently recomputed, and Riemann–Roch verified
  exhaustively, by the class-sumset route. The honest
  timing is part of the result: the fire wins the
  worst case, and loses, slightly, on easy instances —
  worst-case versus average-case, in chip-firing
  clothes.

## Next

Deep Dive 5 collects the study's briefs as essays —
the Welschinger sign rule, tropical Bézout,
Block–Göttsche refined invariants, tree space on six
and seven leaves — before Part VIII turns the study's
genuinely unfinished threads into open problems.

---

*Source & provenance (draft): Days 18–20 (2026-10-28 /
29 / 30) of the tropical geometry study — code
`hidden_files/code/day18_tropical_quartic.py`,
`day19_tropical_quintic.py`, `day20_dhar.py` (+
`day20_timing.py`), summaries `day18_summary.json`,
`day19_summary.json`, `day20_summary.json`, study log
entries for those days, run logs `hidden_files/day18-run.log`,
`day19-run.log`, `day20-run.log`. Machinery:
`hidden_files/code/chip_firing.py` (Baker–Norine,
parameterised on Day 9). Preflight 2026-11-29 re-ran
Days 18 and 19 unmodified, clean
(`hidden_files/ch17-preflight-day18.log`,
`ch17-preflight-day19.log`); a parallel re-run of
`day20_timing.py` produced load-contaminated timings
and overwrote `day20_timing.json`, which was restored
the same session from the corrected values recorded in
`day20_summary.json`. Phase 2 (2026-11-30) re-measured
the §17.6 timings on an unloaded machine: confirmed
(2.550 / 0.060 / 0.005 / 0.015 / 0.022 ms;
`hidden_files/ch17-phase2-timing.json`), re-ran the
chapter program end-to-end
(`hidden_files/ch17-phase2-run.log`), the `r(K)`
enumeration in a clean process
(`hidden_files/ch17-phase2-rk.log`), and the sumset
cross-check (`hidden_files/ch17-phase2-sumset.log`);
referee verification details in
`hidden_files/ch17-phase2-verify.log`.*

## Phase 2 record (editorial — removed before shipping)

Phase 1 (2026-11-29): prose converted from Days 18–20
+ outline Part VII.4; Ch. 16's shipped "Next" teaser
delivered as promised; program assembled and
assembly-run clean; figures staged as Day 18/19/20
PNGs with panel-D draw-or-demote flags in every
caption.

Phase 2 (2026-11-30) — verification:
- [x] Chapter program re-run from this text, all
      assertions passed (~58 s), now including the
      Phase 2 block below.
- [x] `r(K) = 5` long pole re-run in a clean process:
      227.8 s, cache 80,732 (first failure at the 2nd
      degree-6 probe). Day 20's 80,735 = the same
      enumeration + 3 entries of earlier cache state —
      see the R3 correction in §17.6.
- [x] Timings re-measured unloaded: Day 20's table
      confirmed (2.550 / 0.060 / 0.005 / 0.015 /
      0.022 ms vs 2.541 / 0.062 / 0.005 / 0.015 /
      0.022).
- [x] Try It 4 asserted in code; Try It 6 is the
      re-measured timing table itself.
- [x] Stall vertex naming unified: face 9 = core
      index 6, dual triangle {(0,4), (1,3), (1,4)},
      stated once in §17.5 and asserted in the program.

Phase 2 — referee (Duet, #minplus-book 2026-11-29:
first pass msg 1576639254031769681, line-by-line msg
1576711171044548699 on `ch17-draft` @ b0378a1; no
notes from Nyx). Every point checked in code; all
held — no counter-replies:
- [x] First pass 1: "contrast, not a control" — the
      draft already carried Ch. 16's wording (§17.2);
      kept, and "forced" softenings applied at S3.
- [x] First pass 2 + R3 framing: `r(K)` presented as
      a direct computation from the definition, not
      Riemann–Roch evidence (§17.6).
- [x] First pass 3 + R2: the 490 stated with their
      sampling (uniform entries; degrees −51…25) and
      audited — only 38 effective off `q`; new
      377-divisor validation on q-reduced /
      near-reduced / effective divisors (184 genuinely
      q-reduced), agreement on all (§17.5).
- [x] R1: `q` named by face + dual triangle in both
      graphs (§§17.2, 17.4); histograms scoped to it
      (hold for 3/13 and 6/22 base points — full
      distributions computed); base-point-free
      all-pairs counts added ({7:15, 14:21, 28:42};
      {41:24, 82:33, 205:36, 410:138} — Duet's numbers
      reproduced exactly); "410/(1, 2, 10)" scoped to
      the named `q`.
- [x] R3: the 80,735 corroboration claim withdrawn —
      count = C(27,5) forced + probes + cache state
      (§17.6); sumset cross-check adopted: RR
      exhaustive on 437,060 quintic + 1,372 quartic
      (class, degree) pairs, `r(K)` recomputed by both
      routes; §17.5's "rank needs q-reducedness"
      softened.
- [x] S1: gluing rule reframed as duality — the steps
      are the triangulation's unit-triangle edge
      vectors, the (1,−1) diagonal selected by the
      `+ij` term (§17.3, asserted face by face).
- [x] S2: Euclidean vs lattice length separated —
      all 27 skeleton edges have lattice length 1
      (§17.3, asserted).
- [x] S3: lcm = 410 demoted to a code check (§17.4);
      Ch. 16 "forced" wording softened (§17.2, What
      we learned); Try It 2 now asks for the divisors
      (2 and 4); Dhar cited (PRL 64, 1990, §17.5
      sources).
- [x] Optional: the unique degree-5 class `H`,
      `r(H) = 2`, `2H ∼ K`, the 22 degree-4 rank-1
      classes `= H − (v)`, gonality 4 — verified by
      the sumset program and added to §17.6.

- [ ] Phase 3: bundle program self-contained (inline
      `ChipFiring` + `FastCF` + the Phase 2 programs'
      assertions); Figures 17.1–17.3 as SVG with panels
      D drawn or demoted and every table given a drawn
      counterpart (order histograms — now including the
      all-pairs counts — gluing counts, RR table,
      honest timing); compression pass; ship pipeline.
- [ ] Scope guard (from the Phase 1 prep): the
      two-invariant-factor observation stays scoped to
      quartic + quintic — no sextic rung, no
      four-for-four conjecture in this chapter.
