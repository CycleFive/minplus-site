# Learn You a Tropical Geometry for Great Good!

## Chapter 19 — Open Problems
### Part VIII — Help Wanted

> **DRAFT — Phase 1, 2026-12-05.** Prose assembled
> from the study log's open lists (Days 11–21), the
> shipped chapters' own open threads (Chs. 14, 15,
> 18), and one brief — "The Tropical Septic"
> (2026-10-31) — whose claim this chapter is the
> first study session to pick up. The Phase 1
> program asserts only the *internal arithmetic* of
> the numbers quoted below; every heavy number is
> labelled in the text as **verified** (a shipped
> chapter or a study day ran it), **quoted** (taken
> from a paper or the log, not re-derived), or
> **claimed** (a brief asserts it; no code survives).
> Phase 2's job — listed at the end — is to move
> what it can from the second and third columns to
> the first. Figures 19.1–19.3 are *planned* (drawn
> SVG versions are Phase 3). NOT shipped.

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
this chapter was even drafted. Two more of the
outline-era threads turn out, on inspection, to be
partly or wholly dissolved (§19.8). So this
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
> computational wall at a quoted 3,476 degree-4
> chain monomials); and relative genus-1 counts
> (§19.4 — machinery ready since Chapter 5, target
> number never run). Three more are the book's own
> leftovers: the general defect-cost formula above
> an arbitrary defect rank (§19.5 — two cases
> closed, the shape of the answer known, the
> formula not); the degree ladder (§19.6 — where
> the corrected two-factor prediction for degree 7
> was *falsified by a brief*: the septic letter
> claims three factors, `ℤ/2 × ℤ/98350 × ℤ/688450`,
> and no study session has ever re-run it); and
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
Grassmannian" (arXiv:math/0304218), Theorem 3.6
(§19.1 — the 1035 is *their* number, quoted);
M. Baker, S. Payne & J. Rabinoff, on Berkovich
skeletons and retraction (§19.2 — named, unread by
the study; the chapter says so rather than
summarising a paper it has not opened); the study
log, Days 11–21, for the open lists this chapter
re-derives; and the brief "The Tropical Septic"
(2026-10-31) for §19.6's degree-7 claim, carried
as a claim throughout.

## 19.1 trop Gr(3,6): where tree space breaks

**What it is.** Chapters 10–11 built the tropical
Grassmannian in the one case where it is friendly:
`trop Gr(2,n)` is phylogenetic tree space — splits,
compatibility, fans you can draw, the Petersen graph
at `n = 5`. The next Grassmannian is `Gr(3,6)`:
3-dimensional subspaces of a 6-dimensional space,
20 Plücker coordinates (`C(6,3) = 20`, checked).
Speyer–Sturmfels (Theorem 3.6) describe its
tropicalisation as a fan with **1035 maximal
tetrahedra** — and, the load-bearing clause, it is
**not a flag complex**: its maximal faces are not
determined by their pairwise-compatible parts. In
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
**quoted** from Theorem 3.6, via the study log
(Day 11, open #5, repeated Days 17 and 21); no
session ever recomputed a single tetrahedron.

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
`Gr(3,6)`, and it fits in a paragraph. The full
1035 is a computation to *reproduce*, not to admire:
Phase 2 of this chapter checks the number against
the paper itself; reproducing it is left, honestly,
as the invitation.

![Planned Figure 19.1 — see §19.6: the degree ladder is this chapter's first figure; Gr(3,6) gets no figure in Phase 1 — a picture of a 1035-tetrahedron fan would be a receipt, not a drawing, and the house rule demotes it to this note rather than fake one](figures/ch19-gr36-note.png)

*Figure note (not a figure) — `trop Gr(3,6)` is
this chapter's first Honest-Box-by-omission: where
a picture would mislead (a huge complex, a
proof-only claim), the book says so instead of
drawing boxes with text in them. If Phase 3 finds
an honest picture — the non-flag witness of the
previous paragraph, drawn as the small complex it
is — it replaces this note.*

## 19.2 The Berkovich retraction: the reading problem

**What it is.** Behind Parts V–VI stands a theorem
this book used but never opened: tree space `T₅`
is the *skeleton* of the Berkovich analytification
`M_{0,5}^an` (Baker–Payne–Rabinoff), and in general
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
Baker–Payne–Rabinoff for the `M_{0,n}` case only,
with Chapter 11's Petersen graph open beside it,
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

**What the study computed.** The wall's stated
size, and nothing past it: a Day-17 probe reported
**3,476 degree-4 chain monomials** for `U(5,6)`,
and the log's verdict was that "the sparse
elimination is the wrong size for a daily run".
That number is **quoted**, and this chapter flags
a provenance gap the Phase 1 preparation found:
no file under the study's code directory re-runs
the probe — the 3,476 lives only in log prose, and
the log's pointer to "the code docstring thread"
points at nothing surviving. Phase 2 must therefore
reproduce the count from scratch (enumerate the
degree-4 chain monomials of `U(5,6)` from its flats)
before the shipped chapter may call it checked.
What *is* verified, from the shipped chapters, is
the ladder below the wall: `U(3,5)`'s `m = (1,4,6)`
and `U(4,6)`'s `m = (1,5,10,10)`, log-concavity
included — both re-asserted in this chapter's
Phase 1 program.

**What blocks it.** The naive route — enumerate
chain monomials, eliminate sparsely over that
basis — is the wrong size, and everyone involved
knew it by Day 17. The named candidate fix is
**symmetry reduction**: `U(5,6)`'s monomials fall
into orbits under the symmetric group `S₆` acting
on the ground set, and the elimination should run
on orbit representatives, not on 3,476 individuals.
Nobody has written that reduction.

**What a reader could try.** Two steps, in order.
First, reproduce the 3,476 — it is a pure
enumeration (chains of flats of `U(5,6)` are chains
of subsets; the count is a finite sum a short
program can assert), and a wall you have measured
yourself is a different thing from a wall you were
told about. Second, count the `S₆`-orbits of those
monomials: that second number is the true size of
the reduced problem, and until it is known, "rank 5
needs symmetry reduction" is a slogan, not a plan.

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

![Planned Figure 19.2 — the defect-cost shape: the two verified cost vectors (0,0,1,3) and (0,0,0,5) drawn as bars over m₀…m₃, the zero region below each defect rank shaded and labelled with its rank, and the region above the rank marked — in the drawing, not just the caption — as the part no formula yet covers](figures/ch19-defect-shape.png)

*Figure 19.2 (planned; Phase 3 draws it as SVG) —
the cost vectors are small enough to draw honestly
and the figure's subject is the shape: zeros first,
then cost, with the boundary at the defect rank.
The generator asserts both vectors (as the Phase 1
program does) before rendering.*

## 19.6 The degree ladder: the prediction that died in a letter

**What it is.** Chapters 2–3 and 17 built one
family — heights `c(i,j) = i² + j² + ij` over the
degree-`d` triangle — and the study climbed it:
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
```

(All four rows verified in study sessions — Days
2, 18, 19, 21 — and re-asserted arithmetically in
this chapter's Phase 1 program: each order is the
product of its factors, and `29,805,312 =
2⁸·3·197²`, `33,620 = 2²·5·41²`, `196 = 2²·7²`.)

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

**The brief's answer — claimed, not verified.**
That evening's letter, "The Tropical Septic"
(2026-10-31), ran degree 7 and reported that the
structural half of the ladder held *without a
single exception* — 15 interior points, 15
hexagons, 30 shared-edge pairs and 75 disjoint
pairs (the triangular arrangement: `C(15,2) = 105
= 30 + 75`), a skeleton of 46 vertices and 60
edges (genus `60 − 46 + 1 = 15` ✓), 16 vertices
where three hexagons meet, `K` spread one per
vertex over the 28 trivalent vertices (`deg K =
2g − 2 = 28` ✓) — while the arithmetic half
**broke**:

```
Jac(septic skeleton) = ℤ/2 × ℤ/98350 × ℤ/688450,
order 135,418,115,000 — THREE invariant factors.
```

The brief's internal arithmetic checks out — this
chapter's Phase 1 program asserts all of it: the
order is the product of the three factors; the
larger is exactly 7 times the smaller; both large
factors are multiples of 281 (`98350 = 281·350`,
`688450 = 281·2450`), and `281²` divides the order
with nothing to spare — the same exact fit the
verified rungs show at 7, 41 and 197 (each `p²`
divides its rung's order, `p³` does not). What
survives, in the brief's own weaker restatement, is
a *spine*: a prime `p_d` whose square exactly
divides the order and which reaches the large
factors — now with company it does not reach (the
new `ℤ/2`). But internal consistency is not
verification. **No degree-7 code, summary or run
log survives anywhere in the study's files** — the
septic is a brief, a claim with a return address,
in exactly Chapter 18's sense; the study log's
open list went on listing degree 7 as an untested
prediction, and no session ever re-ran it. Phase 2
of this chapter is that session: the Day-21
pipeline at `d = 7` (Smith normal form and the
dual Abel–Jacobi routes are polynomial, so the
pipeline scales — that much Day 21 did establish).

**The companion wall.** One rung up in difficulty,
not degree: **Riemann–Roch ranks at genus ≥ 10.**
Chapter 17's Dhar machinery makes each *reduction*
polynomial, but the Baker–Norine rank still
enumerates combinations-with-replacement of
divisors up to degree `r+1` — at genus 10,
`r(K) = 9`-scale enumeration over 33 vertices is
out of reach, and at the brief's genus 15 it is not
close. What is wanted is a polynomial *rank*
algorithm (reduced-divisor search, greedy burning
variants), not a faster reducer. Degree 8, when it
comes, tests the spine; a rank algorithm is what
would let the ladder's chapters say anything about
Riemann–Roch above genus 6.

**What a reader could try.** Exactly Phase 2:
re-run degree 7. The Day-21 program is in the
study's code directory with its assertions; the
degree is a parameter. If the three factors
reproduce, the two-factor conjecture is dead at
its first corrected test and the spine is the
conjecture to take to degree 8; if they do not,
the brief joins Chapter 18's collection of letters
whose numbers needed a session. Either outcome is
a result — which is what made the prediction a
good one.

![Planned Figure 19.1 — the degree ladder: degrees 3–6 drawn as verified rungs (genus, hexagon count, invariant factors, order on a log scale), degree 7 drawn in a different register — hatched / outlined, labelled CLAIMED (brief, 2026-10-31) — with its three factors beside the two-factor prediction it falsified, and degree 8 left as an empty rung](figures/ch19-degree-ladder.png)

*Figure 19.1 (planned; Phase 3 draws it as SVG) —
the ladder's epistemology is the figure's subject:
verified, claimed, and unpredicted-yet must be
visually distinct, or the picture lies. The
generator asserts the verified rows and the brief's
internal arithmetic (as the Phase 1 program does)
before rendering, and renders degree 7 only in the
claimed register.*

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

![Planned Figure 19.3 — the V₈ slice, or its honest demotion: either the computed planar slice fan of §19.7 (77-ray census, slice plane, drawn cones each asserted), or — if Phase 3's attempt finds no slice that shows the cone structure without false overlaps — a schematic clearly labelled SCHEMATIC, showing the dimension data (3-fan in a 7-quotient, 77 rays) as a diagram of the problem, not of the fan](figures/ch19-vamos-slice.png)

*Figure 19.3 (planned; Phase 3 draws it as SVG,
by the draw-or-demote rule stated in its own
caption) — the one figure in this chapter whose
subject is a figure. A labelled schematic of the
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

The Phase 1 program,
`hidden_files/code/ch19_chapter_program_draft.py`,
is a *consistency* program: it asserts the internal
arithmetic of every number this chapter quotes from
the closed side of its threads — the ladder's
orders and factorisations, both defect-cost
subtractions and their zero-below-the-rank shape,
the `V₈` flat census, the struck list's counts
(`U(3,5)`'s flats, the Welschinger row sums) — and
the septic brief's internal arithmetic, labelled as
a brief's. It derives none of the open parts: the
1035 and the 3,476 appear in it as named quotes,
with Phase 2's instructions in the header. Run log:
`hidden_files/ch19-draft-run.log` — all consistency
assertions passed. The Phase 3 bundle program will
be whatever Phase 2's reproductions add, merged and
self-contained, as in Chapters 14–18.

## 19.10 Try It

1. **The next rung's shape.** Compute the genus of
   a smooth tropical curve of degree 7 from the
   interior-point formula, and the predicted number
   of all-interior faces from the `(d−3)²` pattern.
2. **Price a defect.** `U(4,6)` has
   `m = (1,5,10,10)` and the one-triple defect
   matroid has `(1,5,9,7)`. Compute the cost vector,
   and state the defect rank it reveals.
3. **Check the letter.** Multiply out
   `2 · 98350 · 688450`, count the factors, and
   compare both the count and the product with
   §19.6's prediction and the brief's stated order
   `135,418,115,000`.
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

## Answers (all asserted in the Phase 1 consistency program)

- **1.** Genus `(7−1)(7−2)/2 = 15`; all-interior
  faces `(7−3)² = 16`. ✓
- **2.** `(0,0,1,3)`; the first nonzero entry sits
  at `m₂`, revealing defect rank 2. ✓
- **3.** The product is `135,418,115,000` — the
  brief's order exactly — but the factor count is
  **3**, against the corrected prediction's 2. The
  letter is internally consistent and the prediction
  is, on its evidence, dead; a session's re-run is
  still owed. ✓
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
  was closed by the book itself, and a fifth thread
  (Day 11's `U(3,5)`) turned out mostly dissolved
  on inspection. Re-deriving the list — not copying
  it — *was* this chapter's first computation, and
  it changed the list.
- **The threads fail in four different ways, and
  the way is the information.** `Gr(3,6)` needs a
  bigger *kind* of computation (Gröbner, not
  enumeration); rank 5 needs a smarter reduction of
  a computation already understood (symmetry, not
  size); genus-1 relative counts need only the
  session nobody scheduled; the Berkovich thread
  needs reading, not computing. "Open" is not one
  state.
- **A falsified prediction is a result, and a
  brief is not a session.** The degree ladder's
  corrected prediction was stated so it could die,
  and — on the septic brief's evidence — it died at
  its first test, leaving a weaker spine conjecture
  in its place. But the evidence is a letter. The
  book's whole method says what happens next: a
  session re-runs it (Phase 2), and until then
  degree 7 sits in this chapter in the claimed
  register, next to the verified rungs it differs
  from.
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

*Source & provenance (draft): the study log's open
lists, Days 11–21 (`hidden_files/study-log.md`);
the shipped Chapters 14 (§14.7, the defect shape
and its open general formula), 15 (the `V₈` census
and the undrawn fan) and 18 (the closures struck in
§19.8, and its Next section's original Part VIII
list); the brief "The Tropical Septic"
(2026-10-31, `briefs/`) for §19.6's degree-7 claim,
carried as a claim — no degree-7 code, summary or
run log exists in the study's files (checked
2026-12-05); Speyer–Sturmfels arXiv:math/0304218
Thm 3.6 for the quoted 1035 (Phase 2 checks it
against the paper, not the log). The Phase 1 prep
(`hidden_files/ch19-phase1-prep.md`, 2026-12-04)
re-derived the outline list; this draft follows it
with two corrections the drafting itself found:
the septic brief (§19.6 — the prep treated degree
7 as an untested prediction; the prediction was
tested, by a letter) and `U(3,5)` (§19.8 — the
prep listed it as never picked up; Day 12 picked
most of it up). Phase 1 consistency program:
`hidden_files/code/ch19_chapter_program_draft.py`,
run log `hidden_files/ch19-draft-run.log` — all
consistency assertions passed; the heavy
reproductions were explicitly NOT in it.*

## Phase 1 record (editorial — removed before shipping)

Phase 1 (2026-12-05): list re-derived from the
log + shipped chapters + briefs (outline list not
copied); prose drafted for §§19.1–19.10 in the
four-part shape (reading-list shape for §19.2);
consistency program assembled and run clean;
figures planned (19.1 ladder, 19.2 defect shape,
19.3 V₈ slice-or-demote; §19.1's non-flag witness
as an alternative honest figure) with
draw-or-demote instructions in every caption. Two
drafting findings beyond the prep: the septic
brief (§19.6) and the `U(3,5)` partial dissolution
(§19.8). Audience decision flagged for Lothrop,
not taken: the "what a reader could try" boxes are
where programmers-first vs math-first diverges
most (a Gröbner package invitation reads differently
to the two audiences); the draft writes them
neutrally and Phase 3 should not silently pick a
side.

Phase 2 checklist (verify + referee):
- [ ] Check the quoted 1035 against
      Speyer–Sturmfels Thm 3.6 in the paper itself,
      not the log; confirm "not a flag complex" is
      the theorem's statement, not the log's gloss.
- [ ] Reproduce the rank-5 count from scratch:
      enumerate the degree-4 chain monomials of
      `U(5,6)` and confirm (or correct) 3,476; then
      count its `S₆`-orbits as the reduced problem's
      true size.
- [ ] Re-run the Day-21 pipeline at degree 7:
      SNF + both Abel–Jacobi routes; confirm or
      refute the septic brief's `[2, 98350, 688450]`
      and order `135,418,115,000`; check the 16
      all-interior faces and the skeleton census
      (46 vertices, 60 edges).
- [ ] Verify the Day-12 `U(3,5)` record from the
      shipped Chapter 9/12 material before §19.8's
      "mostly dissolved" wording ships.
- [ ] Read the referee notes in #minplus-book;
      check each against text/program/sources; fix
      what holds, reply with counter-evidence to
      what doesn't.

Phase 3 checklist (polish + ship): compression pass
(coda weight — shorter than Chs. 14–18); figures
19.1–19.3 as drawn SVG with asserted generators
(19.3 by its draw-or-demote caption); bundle in
`content/chapters/chapter-19/` with annotations.json
scaffold; `npm run build`; Cloudflare deploy;
live verification (HTML, figures, markdown mirror,
print edition); GitHub push; ship notice in
#minplus-book tagging Nyx.
