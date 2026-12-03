# Learn You a Tropical Geometry for Great Good!

## Chapter 18 — Briefs as Essays
### Deep Dive 5

> **DRAFT — Phase 2, 2026-12-03.** Prose converted from
> the study's six brief letters (see Source & provenance).
> Phase 1's consistency program asserted only the
> *internal arithmetic* of the briefs' stated data.
> Phase 2 (2026-12-03) re-derived the computations
> themselves, in four programs under
> `hidden_files/code/ch18_phase2_*.py`: Table 1 from
> Definition 3.8, row by row; the Bézout nudges in
> exact rational arithmetic, with the Exercise 7
> dual-area check; `G₃`, `G₄` and the Göttsche–
> Schroeter `s`-rows from the Block–Göttsche
> definition; and the `T₆`/`T₇` complexes from the
> splits, with boundary ranks, balancing, links, and
> direct Smith-form runs. Every brief *number*
> survived. Two brief *arguments* did not — the
> Smith-form detour (§18.4) and the `3|4`-split
> attribution (§18.5) — and the referee's notes
> (Duet, 2026-12-02) caught four more errors in this
> draft's Phase 1 text, all fixed below and itemised
> in the Phase 2 record. Figures 18.1–18.4 are still
> *planned* (drawn SVG versions are Phase 3). NOT
> shipped.

Every previous Deep Dive converted study *days* —
sessions that ran code, with assertions, at the time.
This chapter converts something else: six *briefs*,
letters written in the evenings alongside the study,
each reporting a computation the next morning's
session was supposed to redo properly. For four of
the study's loose threads, that morning never came —
the sessions went elsewhere (chip-firing, the
Grassmannian, the quartic ladder), and the letters
were left standing as the only record. This chapter
collects them as what they are: four essays, each
with its claim stated at full strength, its source
named, and — this is the part the earlier chapters
never needed — an explicit account of *what had not
been checked* when the letter was written, essay by
essay, and of what the checking found when Phase 2
finally ran it. The circuit-hyperplane brief is
deliberately absent: it already shipped, as
Chapter 14.

> **The four claims, as the briefs state them. The
> Welschinger sign rule (§18.1): each marked floor
> diagram carries a real multiplicity
> `(−1)^{o_r} · Π w(e)`, zero unless the diagram is
> symmetric under its own point-pairing and every
> even-weight edge contains a point of the
> non-adjacent pairs' markings — and at all-real
> points the rule collapses mod 2, so of the twelve
> rational cubics the lone multiplicity-4 diagram
> drops out and `W₃ = 8`. Tropical Bézout (§18.2):
> stable intersection by ε-nudge gives total
> multiplicity `d₁·d₂` in every position, including
> two curves sharing a ray or a whole segment — and
> the determinant at every floor-diagram vertex since
> Chapter 4 is exactly such an intersection
> multiplicity. Block–Göttsche (§18.3): the refined
> count is one Laurent polynomial,
> `G₃(q) = q + 10 + 1/q`, reading 12 at `q = 1` and 8
> at `q = −1`; the whole complex/real gap lives in
> the single weight-2 elevator diagram, contributing
> `q + 2 + 1/q` — 4 at the complex end, 0 at the real
> end. Tree space (§§18.4–18.5): `T₆` has homology a
> bouquet of 24 two-spheres, integrally and
> torsion-free; `T₇` has Betti numbers
> `(1, 0, 0, 120)`, and its integral homology is
> `ℤ, 0, 0, ℤ¹²⁰`, torsion-free in every degree —
> the brief's one open group, `H₂(T₇; ℤ)`, closed in
> Phase 2 by running the Smith form on the boundary
> map itself, a route the brief had argued (wrongly)
> was unavailable; the correction is the referee's,
> and it is in §18.4.**

The Deep Dive door warning applies, and one more
besides. Chapters 4–6 are assumed for the floor
diagrams (§§18.1, 18.3), Chapters 2–3 for the curves
(§18.2), and Chapters 10–11 for tree space
(§§18.4–18.5). The extra warning is the provenance
one above: in Chapters 14–17, "Checked by code" meant
the study had run the computation. Here it means
that *Phase 2* ran it (2026-12-03) — the Phase 1
draft said "the brief claims" where the earlier
chapters said "the program asserts", and each essay
below now records what the re-derivation confirmed
and what it corrected. That difference is the
chapter's first lesson, and it is deliberate.

Sources: E. Brugallé & G. Mikhalkin, "Floor
decompositions of tropical curves: the planar case"
(arXiv:0812.3354) — Definition 3.8, Theorem 3.9,
Example 3.10 / Table 1 (§18.1; the sourcing was
resolved 2026-12-01 against the paper itself — see
the Honest Box in §18.1); J.-Y. Welschinger,
"Invariants of real symplectic 4-manifolds and lower
bounds in real enumerative geometry", *Invent.
Math.* 162 (2005), 195–234 (the invariant's origin).
F. Block & L. Göttsche, refined tropical curve
counts (§18.3; cross-check in Brugallé–Jaramillo
Puentes; the brief's correction source is
Nicaise–Payne–Schroeter). Morrison's tropical
geometry notes, stable intersection (§18.2 — the
brief names the notes but no edition or exercise
number beyond its own mention of Exercise 7; Phase 2
could not pin the exact edition either, and verified
the Exercise 7 identity directly instead — see
§18.2's Honest Box). D. Speyer & B. Sturmfels, "The
tropical Grassmannian" (arXiv:math/0304218),
Theorem 3.4 (§§18.4–18.5 — the *identification* of
`Gr(2,n)` with tree space is theirs; the bouquet
homotopy type is K. Vogtmann's, from her 1990 work
on Outer space, proved for tree space itself by
M. Robinson & J. Whitehouse (2023). The briefs
verify the homology shadow of that theorem, not the
homotopy statement).

## 18.1 The Welschinger sign rule: counting the real cubics

Chapter 4 counted 12 rational cubics through 8
points, and Chapter 5 learned to count with tangency
conditions. Both counts were *complex* counts: they
count curves over ℂ, where every solution exists
whether or not it can be drawn with real coordinates.
Ask the real question — how many of those cubics can
be chosen real, through real (or conjugate-paired)
points? — and the count changes character. It is no
longer a count but a *signed* count, and the signed
count is the invariant: individual real curves can
appear and disappear as the points move, but the
signed total cannot. That is Welschinger's invariant,
and the floor diagrams of Chapter 4 compute it — once
each diagram is given the right *real* multiplicity.

**The rule (Brugallé–Mikhalkin, Definition 3.8).**
Fix `r`, the number of complex-conjugate point pairs
among the point conditions (so `r = 0` is the
all-real case). The point conditions are labelled
`1, …, s` — for a degree-`d` polygon,
`s = Card(∂Δ ∩ ℤ²) + g − 1`, which is `8` for `Δ₃` —
and they come pre-paired at the top of the label
range: the pairs are `{s−2r+1, s−2r+2}`, …,
`{s−1, s}`. A marking `m` places the labels on the
diagram's edges and floors. Now form `ℑ(m, r)`: the
union of those label pairs `{i, i+1}` whose two
images `m(i)`, `m(i+1)` are **not adjacent** in the
diagram, and let `ρ_{m,r}` be the involution swapping
the two labels inside each pair of `ℑ(m, r)` (and
fixing every other label). The diagram is *r-real*
when `(D, m)` is isomorphic to `(D, m ∘ ρ_{m,r})` —
symmetric under its own non-adjacent pairing. Its
real multiplicity is

```
μ_r^ℝ(D, m) = (−1)^{o_r} · Π_{e ∈ A} w(e),
```

where `A` is the set of edges carrying **no marking
among the first `s − 2r` labels** (the unpaired,
all-real conditions — an edge marked only by one of
the last `2r` labels still counts in `A`), `o_r` is
half the number of vertices of odd divergence among
the floors hit by `m(ℑ(m, r))` — the markings of the
*non-adjacent* pairs only, not the whole marking
set — and the multiplicity is **0** in either of two
cases: the diagram is not r-real, or some
even-weight edge contains no point of `m(ℑ(m, r))`.
Theorem 3.9 then says the Welschinger invariant is
the sum of these signed multiplicities over all
marked diagrams of the given Newton polygon and
genus 0. Phase 2 implemented the definition exactly
as stated here and reproduced Table 1 row by row —
all nine signature vectors
`(μ₀^ℝ, …, μ₄^ℝ)`, the `−1` entries included, and
the row sums `8 − 2r` (see §18.6).

**Predict first — the all-real collapse.** Before
any sign is computed, the `r = 0` case can be read
off Chapter 4's table by pure parity. At `r = 0`
there is no pairing to break symmetry and the sign
works out so that the real multiplicity is the
complex multiplicity *mod 2*: odd survives, even
dies. Chapter 4's nine marked diagrams have complex
multiplicities `4, 1, 1, 1, 1, 1, 1, 1, 1` — one 4
and eight 1s, summing to 12. Mod 2, the 4 drops out
and the eight 1s survive:

```
W₃ = W(Δ₃, 0) = 8.
```

The famous 12 becomes 8 by *deleting one diagram*,
not by reweighting eight. The brief's answer key —
Example 3.10's Table 1 — prints all nine diagrams
with both multiplicity rows, and the full table over
`r` reads

```
r (conjugate pairs):   0    1    2    3    4
W(Δ₃, r) = 8 − 2r:     8    6    4    2    0
```

Each conjugate pair costs exactly 2. Two warnings
the table itself carries: the individual real
multiplicities for `r ≥ 2` go *negative* (Table 1
shows −1 entries) — only the row sums follow
`8 − 2r` — and the nine diagrams split `1 + 5 + 3`
by shape (one diagram of multiplicity 4 with a
single marking; five markings and three markings on
the two multiplicity-1 shapes), exactly the
enumeration Chapter 4's code already produces. That
last agreement *is* established: it is Day 3's
verified enumeration, not the brief's word.

> **Honest Box — the brief mis-cited its own source,
> and the promised session never ran.** The brief
> (2026-10-17) reported the rule as found "in two
> places: the Welschinger recursion paper, which
> proves the floor-diagram formula as Theorem 4.7,
> and the floor-decompositions paper, whose §3.2
> gives the clean absolute version". Both halves of
> that sentence are wrong, and the correction matters
> because this chapter cites the paper, not the
> brief. There is one paper, not two:
> Brugallé–Mikhalkin, arXiv:0812.3354. In it there is
> no Theorem 4.7 — Proposition 4.7 is Mikhalkin's
> finiteness statement for complex tropical curves,
> unrelated to the formula — and §3.2 is not an
> "absolute version": §3.2 *is* the real enumeration
> (Definition 3.8, Theorem 3.9); the absolute version
> is Theorem 3.6 in §3.1. The brief also ends: "Tomorrow
> morning's session codes the rule from the paper's
> definitions and reproduces that table." It did not:
> the next sessions are chip-firing (Chapter 12), and
> the study log kept "Welschinger W₃ = 8 from real
> floor diagrams (still needs a new source)" as an
> open thread through the end of the study; Chapter 5
> even carries the negative result that the count is
> *not* in Dedieu's lectures. So the sourcing gap is
> now closed (this section cites real theorem
> numbers, verified against the paper on 2026-12-01),
> and the *reproduction* gap closed in Phase 2
> (2026-12-03): Definition 3.8 is implemented in
> `ch18_phase2_welschinger_final.py` and Table 1 is
> reproduced row by row, signs and all.
>
> **One word in the paper is not glossed, and the
> table is what pins it down.** Definition 3.8 turns
> on two markings being "adjacent", and the paper
> nowhere says what adjacency means between a floor
> and an elevator. The reading that reproduces
> Table 1 is *incidence*: a floor is adjacent to the
> elevators incident to it, and two edges (or two
> floors) are never adjacent to each other. The
> tempting stronger reading — edges sharing an
> endpoint are adjacent — is *wrong*: it changes
> nothing at `r ≤ 1` but fails at `r = 2`, giving
> row sums `(8, 6, 6, 4, 2)` against the table's
> `(8, 6, 4, 2, 0)`. The chapter states the incidence
> reading in the rule above and flags it here,
> because a reader implementing from the paper alone
> could reasonably choose the other one. (A third
> reading — incidence, plus floors joined by an edge
> counted adjacent — also reproduces the table; `Δ₃`
> does not discriminate between those two.)

![Planned Figure 18.1 — the nine marked floor diagrams of Δ₃ in their 1+5+3 shape split, each labelled with its complex multiplicity and its r = 0 real multiplicity, the multiplicity-4 diagram struck through at the real end: W₃ = 8 drawn as a deletion](figures/ch18-welschinger-table.png)

*Figure 18.1 (planned; Phase 3 draws it as SVG) —
the nine marked diagrams of Example 3.10, grouped
1 + 5 + 3 as in Chapter 4's figure, with the two
multiplicity rows beneath each group. The picture
must show the mod-2 collapse, not just tabulate it:
the μ^ℂ = 4 diagram present in the complex row and
absent in the real row, the eight μ^ℂ = 1 diagrams
unchanged. If the nine diagrams cannot be drawn
legibly at this size, the figure demotes to the
1 + 5 + 3 grouping with the two row sums — it does
not become a text receipt.*

## 18.2 Tropical Bézout: the determinant was an intersection all along

Since Chapter 4, every enumerative count in this
book has multiplied by a small determinant at each
vertex — the floor-diagram multiplicity `Π w²`, and
behind it the local factor `|det(u, v)|` for two
edge directions meeting at a vertex. The chapters
used it; none of them said what it *is*. The Bézout
brief asks, and answers: it is an intersection
multiplicity.

**The problem.** Classical Bézout says two plane
curves of degrees `d₁, d₂` meet in `d₁·d₂` points,
counted with multiplicity. Tropically the statement
needs repair before it can even be false: two
tropical curves can share a whole ray, or a whole
bounded segment, and then they meet in infinitely
many points set-theoretically. Morrison's notes
propose the physical fix the brief implements:
**nudge** one curve by `ε` in a generic direction,
count the ordinary transverse intersections of the
nudged pair — each with multiplicity
`|det(u, v)|` for the two edge directions crossing
there — and declare the *stable intersection* to be
whatever survives as `ε → 0`, with the multiplicities
the nudge counted.

**The three checks** (the brief's, recomputed in
Phase 2 in exact rational arithmetic — the nudge
limits are exact: an intersection point of two
piecewise-linear graphs whose vertices shift by
`ε·w` is affine in `ε` while the combinatorial type
is constant, so the program evaluates at
`ε = 1/10, 1/20, 1/40`, asserts affineness, and
extrapolates to `ε = 0` over the rationals):

```
two tropical lines sharing the east ray
  (vertices at (0,0) and (−1,0)):
  the nudge always produces ONE transverse point,
  converging to (0,0), multiplicity 1 — for each of
  three generic directions tried.
  Total 1 = 1·1.  ✓ (Phase 2)

line (vertex at (1,0)) vs the smooth conic of Ch. 2:
  two transverse points, (0,−1) and (−1.5,−2.5),
  each with |det| = 1.
  Total 2 = 1·2.  ✓ (Phase 2)

the SAME line moved through the origin, sharing a
  whole bounded segment with the conic:
  the nudge produces two points converging on the
  segment's endpoints, (−1,−1) and (−1.5,−1.5),
  multiplicity 1 each — for each of four generic
  directions tried. ((1,1) is not generic here: it
  is parallel to the shared segment, so the "nudge"
  slides along the overlap and nothing resolves.)
  Total 2 = 1·2.  ✓ (Phase 2)
```

The third check is the theorem's content: a shared
segment, which set-theoretically is infinitely many
intersections, resolves under the nudge into exactly
its two endpoints, and the total does not change.
Bézout's number is conserved not because the
intersections are always transverse, but because the
limit remembers what the degenerate position was
hiding.

**The payoff.** At every vertex of the smooth conic,
the determinant of each pair of incident edges is 1.
At three of the four vertices the primitive
directions are `(1,0)`, `(0,1)`, `(−1,−1)`; at the
central vertex — the one dual to the subdivision's
inner triangle — they are `(1,1)`, `(−1,0)`,
`(0,−1)`. (The Phase 1 draft printed the first set
at the central vertex too; those are the *dual
triangle's* edge directions, not the curve's. Every
determinant is 1 either way, which is how the slip
survived — the referee caught it.) The Phase 2
program checks all twelve pairwise determinants
against the dual triangles, and this is exactly
Morrison's Exercise 7 identity: at each vertex,
`|det|` of two incident edge directions equals the
normalized area of the dual triangle — and all four
dual triangles are unit, so all twelve determinants
are 1. The brief's closing observation identifies
that 1 in two ways: it is the intersection
multiplicity of the two edges crossing there, and
it is the normalized area of the dual face. So the
vertex weight inside every floor diagram since
Chapter 4 was never a bookkeeping fudge factor: it
is the local intersection number of the two edges,
which is the area of the dual face. Three chapters
of multiplicities get their geometric meaning in one
sentence.

> **Honest Box — two phantom violations, both the
> brief's own.** The brief reports its errors with
> the same care as its results, and the chapter keeps
> them. First: a max-convention line was intersected
> with the study's min-convention conic, producing
> *four* intersections — an apparent Bézout violation
> that was entirely a sign-convention mix (the book
> is min-plus throughout; the sidebar in Chapter 1
> flags exactly this split in the literature).
> Second: a lattice-length bug conjured a phantom
> intersection point past the end of a segment. Both
> fixed; the two-point answer held. The brief also
> leaves one thing honestly unresolved — what the
> reflected four points of the first error "would
> have meant in their own right" — and this chapter
> leaves it unresolved too. And the status gap: the
> brief ends by promising a re-run "from Morrison's
> own definitions, including the Exercise 7 dual-area
> check". No such re-run appears in the study log —
> Phase 2 supplied it (2026-12-03): the three nudges
> recomputed exactly, as above, and the dual-area
> identity checked at all four vertices. One item
> stays open, and it is bibliographic, not
> mathematical: the brief names "Morrison's tropical
> geometry notes" with no edition, and Phase 2 could
> not pin which notes, or which Exercise 7, it meant.
> The identity the exercise states is verified here
> directly, so nothing in the chapter's mathematics
> waits on the pin — but the citation remains the
> brief's, unpinned, and the chapter says so rather
> than inventing one.

![Planned Figure 18.2 — stable intersection by nudging: left, two lines sharing the east ray and the single transverse point the nudge produces, converging to the origin; right, the line sharing a bounded segment with the conic, the segment resolving into its two endpoints](figures/ch18-bezout-nudge.png)

*Figure 18.2 (planned; Phase 3 draws it as SVG) —
the two degenerate positions and their resolutions.
Both panels must draw the actual curves of
Chapters 1–2 (the tripod; the smooth conic with its
four vertices), the shared ray/segment marked, and
the nudged curve dashed with its transverse points —
the limit made visible. The transverse line–conic
position (two points, no degeneracy) is the natural
third panel if space allows.*

## 18.3 Block–Göttsche: one polynomial, two counts

§18.1 ended with a collapse: at `q = −1`, in
disguise, even multiplicities die. The
Block–Göttsche brief, written the following night,
shows the machine the collapse is a shadow of.
Replace each floor diagram's complex multiplicity —
a product of *squares of integers*, `Π w²` — by a
product of squares of *quantum integers*,
`[w]_q²`, where Block–Göttsche's quantum integer is

```
[w]_q = (q^{w/2} − q^{−w/2}) / (q^{1/2} − q^{−1/2})
      = q^{(w−1)/2} + q^{(w−3)/2} + … + q^{−(w−1)/2},
```

a Laurent polynomial in `q^{1/2}` whose value at
`q = 1` is the integer `w`. The half-steps are the
definition, not a typo: with integer steps instead,
`[2]_q` would be `q + 1/q` and its square
`q² + 2 + 1/q²` — which is `4` at `q = −1`, and the
mechanism this whole section runs on would not
exist. With the half-steps, `[2]_q = q^{1/2} +
q^{−1/2}` and `[2]_q² = q + 2 + 1/q`, which is `0`
at `q = −1`. (This chapter's Phase 1 draft printed
the integer-step form; the referee caught it, and
the Honest Box below keeps both errors on record.)
Sum the squares over the same marked diagrams. The
result is a Laurent polynomial in `q` — a *refined
invariant* — and the brief's cubic computation is:

```
G₃(q) = q + 10 + 1/q.
       q = 1:   12   (the complex count, Chapter 4)
       q = −1:   8   (the real count, §18.1)
```

The 12 and the 8 were never two answers. They are
one polynomial read at two points — and the
polynomial says where the difference lives. Of
Chapter 4's three shapes, only the one carrying a
weight-2 elevator has a non-constant refined
contribution:

```
weight-2 elevator diagram:   q + 2 + 1/q
    at q = 1:   4      at q = −1:   0
the other eight diagrams:    8 (constant)
    at q = 1:   8      at q = −1:   8
```

So `12 = 8 + 4` at the complex end becomes
`8 = 8 + 0` at the real end. The mechanism is the
quantum integer at `q = −1`: `[w]_{-1}` vanishes for
even `w` and is `±1` for odd `w`, so the squared
factor `[w]_q²` at `q = −1` is exactly `w mod 2` —
1 for odd weights, 0 for even. §18.1's mod-2
collapse is this vanishing, seen from the real side:
the gears behind the parity argument are quantum
integers specialising. Phase 2 derived the
polynomials from the definition above, over the
same Day-3-style enumerations the complex counts
came from: `G₃(q)` from the nine marked diagrams,
`G₄(q)` from all 303 marked diagrams at degree 4 —
both exactly as printed, palindromes included.

**The `s > 0` rows.** The refined count has its own
analogue of §18.1's pairing parameter: Göttsche–
Schroeter's version pairs up the top `s` label pairs
and changes the local factor — a paired elevator
contributes `[w](q²)`, a compatible pair of
elevators with a common floor contributes a
three-factor term divided by `[2](q)`, and an
incompatible pairing contributes 0. Phase 2 derived
these rows from that definition too. At degree 3
the answer is one formula,

```
G_{Δ₃}(0; s) = q + (10 − 2s) + 1/q,    s = 0, …, 4,
```

with the per-diagram multiplicities matching
Brugallé–Jaramillo Puentes' printed table at every
`s`; at degree 4 all six rows `s = 0, …, 5` match
theirs as well. And the ends tell the §18.1 story
again: at `q = −1` the degree-3 rows read
`8 − 2s`, and the degree-4 rows read
`240, 144, 80, 40, 16, 0` — precisely the
Welschinger numbers `W(Δ, s)`. One scope warning,
which Brugallé–Jaramillo Puentes state explicitly
and the Phase 1 draft missed: the agreement at
`q = −1` is an agreement of *totals*. Diagram by
diagram, the Göttsche–Schroeter multiplicity at
`q = −1` is **not** Brugallé–Mikhalkin's `μ^ℝ` —
the two real counts are different refinements that
happen to land on the same sum. "The real count is
the refined count at `q = −1`" is an `s = 0`
statement (and a statement about sums for `s > 0`),
and the chapter scopes it that way wherever it
appears.

**The quartic cross-check.** The brief ran the same
refinement at degree 4 and reports the polynomial

```
G₄(q) = q³ + 13q² + 94q + 404 + 94/q + 13/q² + 1/q³,
```

matching the published value in Brugallé–Jaramillo
Puentes *term by term* — every coefficient, not just
the evaluations. Its ends are `G₄(1) = 620`, which
is Chapter 4's independently established Kontsevich
number for rational quartics, and `G₄(−1) = 240`,
the real quartic count — a number the study had
never computed by any other route. A polynomial that
is palindromic (`q ↔ 1/q` symmetric), pinned at
one end by a number the study verified in-code on
Day 3, and matching a published table coefficient
by coefficient, is a stronger claim than either end
alone — which is exactly why Phase 2 derived it
rather than admiring it: the Phase 2 program sums
`Π [w]_q²` over all 303 marked quartic diagrams and
gets this polynomial, coefficient by coefficient,
from the definition.

> **Honest Box — two wrong quantum integers.** This
> section's definition has now been wrong twice, in
> opposite directions, and both errors are the same
> lesson. The brief's first version squared the
> wrong factor and produced half-integer exponents —
> a Laurent "polynomial" that was not one; a
> published example in Nicaise–Payne–Schroeter set
> it straight, and the corrected version is the one
> whose degree-4 output matched term by term. Then
> this chapter's Phase 1 draft printed the quantum
> integer with *integer* steps,
> `[w]_q = q^{w−1} + q^{w−3} + … + q^{−(w−1)}` —
> a cleaner-looking formula that is not
> Block–Göttsche's: it gives
> `[2]_q² = q² + 2 + q⁻²`, whose value at `q = −1`
> is `4`, not `0`, so the elevator never dies and
> the section's central claim collapses. The
> referee's recomputation caught it. Block–Göttsche's
> definition is the half-step one printed above;
> relative to it, both errors are visible as what
> they are — one put the halves in the answer, the
> other left them out of the definition. The Phase 2
> program asserts the arithmetic both ways, so the
> distinction is checked, not just narrated:
> integer-step `[2]_q²` is `q² + 2 + q⁻²` (value 4
> at `−1`); half-step `[2]_q²` is `q + 2 + 1/q`
> (value 0).

![Planned Figure 18.3 — the q-dial: G₃(q) drawn as a Laurent polynomial whose two marked evaluations are 12 (q = 1) and 8 (q = −1), with the elevator diagram's contribution q + 2 + 1/q drawn separately, falling to 0 at q = −1 while the constant 8 runs flat beneath both](figures/ch18-refined-dial.png)

*Figure 18.3 (planned; Phase 3 draws it as SVG) —
the refinement as a dial, not a table: the total
and the elevator contribution as functions on the
`q`-axis (or the unit circle, if the drawing prefers),
the two specialisations `q = ±1` marked, and the
elevator's death at `−1` visible as its curve
crossing zero. The degree-4 polynomial's ends
(620, 240) belong in a small inset, drawn as bars —
the gap between the ends *is* the figure's subject
at both degrees.*

## 18.4 Tree space on six leaves: the graph becomes a complex

Chapters 10–11 built tree space `T_n` — the link of
the tropical Grassmannian `Gr(2,n)`, whose points are
splits of `n` leaves and whose faces are sets of
pairwise compatible splits, i.e. trees. At `n = 4`
the link is three points; at `n = 5` it is the
Petersen graph (Chapter 11). Speyer–Sturmfels
(Theorem 3.4) identify the Grassmannian with this
tree space; what the space *is*, up to homotopy —
a bouquet of `(n−2)!` spheres of dimension `n−4` —
is Vogtmann's theorem (1990, proved via Outer
space), established for tree space itself by
Robinson–Whitehouse (2023). (The Phase 1 draft
credited the bouquet to Speyer–Sturmfels; the
referee corrected the attribution.) At `n = 6`
the link stops being a graph. The brief of
2026-10-22 works out what it becomes instead — a
two-dimensional complex — and verifies the theorem's
homology shadow degree by degree.

**Predict first.** The Euler characteristic alone
cannot settle the homology: it gives one alternating
sum, and many spaces share it. The brief says so in
as many words — `χ = 25` "fits 24 spheres, but it
also fits messier spaces with some one-dimensional
homology traded against more spheres". So the
prediction `(6−2)! = 24` is the target, and the
boundary maps are the test.

**The anatomy** (the brief's census; Phase 2
rebuilt the complex from the splits and re-derived
every count by enumeration):

```
splits: 25 = 15 pair-isolating (2|4) + 10 of type 3|3
compatible pairs (edges of the complex): 105
triangles (maximal faces = trivalent 6-leaf trees): 105
  = 15 snowflakes + 90 caterpillars
no two 3|3 splits are ever compatible — so every
  triangle contains at most one, which is why the
  caterpillars (one 3|3 split, centre of a short
  path) outnumber the snowflakes (three pair splits
  around a central vertex) six to one.
```

**The local pictures** are the brief's charm, and
they reach back to Chapter 11. Fix a pair-isolating
split and look at the link of that vertex inside
`T₆` — the neighbourhood of trees containing it.
Collapsing the pair to a single leaf turns the
problem into the five-leaf one, and the neighbourhood
*is the Petersen graph again*. Fix instead a `3|3`
split: the only remaining freedom is choosing a pair
to refine on one side or the other, three choices
per side, every choice on one side compatible with
every choice on the other — the neighbourhood is the
complete bipartite graph `K_{3,3}`. The two split
types have different local geometry, and the complex
knows it. (Phase 2 verified both links from the face
lists: the pair link has 10 vertices, 15 edges, is
3-regular, and has no cycles of length 3 or 4 — the
Petersen graph's fingerprint, as in Chapter 11; the
`3|3` link is `K_{3,3}` on the nose.)

**The homology.** The brief built the two boundary
maps of the complex and computed their ranks:

```
rank ∂₁ = 24,   rank ∂₂ = 81
b₀ = 25 − 24 = 1          (one component)
b₁ = 105 − 24 − 81 = 0    (no loops)
b₂ = 105 − 81 = 24        (the spheres)
```

Betti numbers `(1, 0, 24)`: the predicted bouquet of
24 two-spheres, checked *separately in each degree*,
not inferred from `χ`. Phase 2 recomputed the ranks
from the splits — `∂² = 0` checked entrywise over
ℤ, ranks over ℚ confirmed by three primes and a
kernel trap — and got the brief's `24` and `81`.
Balancing, Chapter 11's closed-form check one
dimension down, was also verified by the brief at
all 105 ridges (the faces where maximal cones meet),
with the coefficients splitting by split type; and
the brief owns a false pass of its own here — an
early fan check used the wrong sign for its cone
generators (Chapter 10's Honest Box, the sign typo
in Speyer–Sturmfels (8), in reverse) and *still
passed*, because random points almost never land in
so thin a fan. The re-run used points built to lie
inside the cones, and holds in both directions. A
test that cannot fail is not a test; the brief
caught its own, and Phase 2 re-ran the strong
version on both complexes: points built inside each
maximal cone satisfy the four-point condition on all
105 cones, and the wrong-sign points violate it on
all 105 — the test now demonstrably *can* fail, and
doesn't.

**Integral homology** (the follow-up brief,
2026-10-23). Rational Betti numbers leave a door
open: over ℤ, a group can be finite and invisible
over ℚ — `ℤ --×2--> ℤ` is the standard exhibit,
rationally an isomorphism, integrally leaving `ℤ/2`
behind. The brief closed the door for `T₆`, but by a
detour that Phase 2 — prompted by the referee — has
shown was unnecessary, and the chapter keeps the
correction visible because it is the same correction
that closes §18.5. The brief argued that Smith
normal form "cannot be run on the boundary map
directly", since that would measure the image
against the wrong lattice, and instead built an
integral basis of the *cycle space itself*, from a
spanning tree of the 1-skeleton: the 81 edges
outside the tree each close a fundamental cycle, and
those 81 cycles are a genuine ℤ-basis of
`ker ∂₁`. In that basis the boundary map's Smith
form has **every diagonal entry equal to 1**, so the
quotient really is zero, not rationally zero. The
conclusion is right; the premise is not. The Smith
form of `∂₂` *itself* detects the torsion of `H₁`:
the torsion coefficients of `H_k` are the elementary
divisors of `∂_{k+1}`, because `C_k / ker ∂_k` is
free — the "wrong lattice" worry applies to reading
a quotient off a *rank*, not to the Smith form.
Phase 2 ran it both ways: directly on `∂₂`, where a
unit-pivot elimination clears the map with 81 pivots
of `±1` and no other elementary divisors, and in the
brief's fundamental-cycle basis, where the same
elimination again finds 81 unit pivots (the change
of basis is verified entrywise, `BX = ∂₂`). Both
routes give

```
H_*(T₆; ℤ) = ℤ, 0, ℤ²⁴   — torsion-free, exactly the
bouquet's integral homology.
```

![Planned Figure 18.4 — the anatomy of T₆: a snowflake triangle and a caterpillar triangle drawn as the trees they are, the two neighbourhoods drawn (Petersen graph at a pair split; K_{3,3} at a 3|3 split), and the Betti receipts (25, 105, 105; ranks 24, 81; Betti (1, 0, 24)) as drawn bars](figures/ch18-tree-space-t6-t7.png)

*Figure 18.4 (planned; Phase 3 draws it as SVG) —
four panels: A, the two triangle shapes as trees
(snowflake: three pairs around one vertex;
caterpillar: the 3|3 split central); B, the Petersen
neighbourhood; C, the `K_{3,3}` neighbourhood; D, the
homology arithmetic drawn (census bars and the rank
subtractions giving `(1, 0, 24)`). A second figure
for `T₇` (§18.5) is a Phase 3 decision: if panel D
generalises cleanly to the four-term `T₇` chain, one
figure serves both sections; otherwise `T₇` gets its
own, with the join neighbourhood (three points joined
to the Petersen graph) as its centrepiece.*

## 18.5 Tree space on seven leaves: 120 spheres, and the open group closes

Seven leaves raise every count and add one
dimension: `T₇` is a 3-dimensional complex, and the
prediction is `(7−2)! = 120` three-spheres. The
brief of 2026-10-23 builds the whole complex from
the splits and *proves* the rational count — its
words: "this is not just an Euler characteristic
pointing the right way".

```
splits: 56 = 21 pair-isolating (2|5) + 35 of type 3|4
compatible pairs: 490
compatible triples: 1,260
maximal trees: 945 = 630 path-shaped (2 cherries)
                  + 315 branching (3 cherries)
χ = 56 − 490 + 1,260 − 945 = −119 = 1 − 120  ✓
```

The Euler sum is consistent with 120 spheres and
nothing else — and, as in §18.4, proves neither.
The proof is in the boundary maps. The brief wrote
down all three, checked `∂² = 0` over the integers,
and computed the ranks *modulo three different
primes* — a rank over ℚ is trapped between its
mod-`p` values below and the previous map's kernel
above, and the traps close:

```
ranks: 55, 435, 825
b₀ = 56 − 55 = 1
b₁ = 490 − 55 − 435 = 0
b₂ = 1,260 − 435 − 825 = 0
b₃ = 945 − 825 = 120
Betti (1, 0, 0, 120) over ℚ — no room to move.
```

(All of this arithmetic — censuses, `χ`, Betti
numbers, and the incidence check below — was
recomputed from the splits in Phase 2: the three
boundary maps built explicitly, `∂² = 0` over ℤ,
the ranks by three primes and the kernel trap,
agreeing with the brief's `55, 435, 825`.)

**How the smaller spaces sit inside.** Two local
pictures, both exact. Pin a cherry — the pair split
`{1,2}` — and collapse it to one leaf: the
neighbourhood matches `T₆` *face for face*, not
merely in count; Chapter 11's five-leaf Petersen
neighbourhood inside `T₆` (§18.4) is the same move
one rung down, so the tree spaces nest by
cherry-collapse all the way down the ladder. At a
`3|4` split the picture *divides* instead: 3
neighbours refine the small side, 10 refine the
large side (and carry the Petersen graph among
them), and every neighbour from one side is
compatible with every neighbour from the other — so
the neighbourhood is the **join** of 3 isolated
points with the Petersen graph. (Phase 2 verified
the join from the face lists: 13 link vertices, the
3 small-side neighbours pairwise non-adjacent, the
10 large-side neighbours inducing the Petersen
graph, and every cross pair adjacent.) Seven is
also the first size where two `3|4` splits can be
compatible with each other — and Phase 2's
enumeration locates them precisely: the two
compatible `3|4` splits live in the **path-shaped**
trees. Each of the 630 path-shaped trees carries
*two* `3|4` splits; each of the 315 branching trees
carries exactly *one*. (The brief's census attached
the pair to the branching shape; the count
`630 + 315 = 945` was right and the attribution was
backwards. The double count agrees both ways:
`630·2 + 315·1 = 1,575 = 35 × 45`, each `3|4` split
lying in 45 maximal trees.) Every compatible triple
sits in exactly 3 finished trees — the unfinished
tree has one four-way vertex, and four branches pair
up in exactly 3 ways — an incidence identity the
Phase 2 program double-counts (`1,260 × 3 = 945 ×
4`). Balancing held at all 1,260 ridges, checked in
Phase 2 over the rationals with exact arithmetic —
subsuming the brief's one concrete ridge (the three
cherries `{1,2}, {3,4}, {5,6}` meeting leaf 7),
which it had checked over the integers with no
modular shortcut.

**The integral question — closed in Phase 2.** The
integral follow-up (§18.4) pushed the spanning-tree
cycle basis method to `T₇` and settled degrees 0, 1,
and 3,

```
H₀ = ℤ,   H₁ = 0,   H₃ = ℤ¹²⁰,   all torsion-free,
```

but left degree 2 open: rationally zero, so
integrally at most a finite torsion group — "but
there is not yet an integer basis for the 2-cycles
in which to run the Smith form and decide whether
even that is there". The brief kept it "named and
open rather than let the rest of `T₇` blur into a
claim that it is finished". Phase 2 closes it, by
§18.4's correction: no cycle basis is needed,
because the elementary divisors of `∂₃` *are* the
torsion coefficients of `H₂` (`C₂ / ker ∂₂` is
free). The Phase 2 program ran the Smith
computation directly on all three boundary maps of
`T₇`: unit-pivot eliminations clear `∂₁`, `∂₂`,
`∂₃` with 55, 435, and 825 pivots of `±1`
respectively and no other elementary divisors. So
there is no torsion anywhere, and the integral
statement is complete:

```
H_*(T₇; ℤ) = ℤ, 0, 0, ℤ¹²⁰   — torsion-free in
every degree.
```

What genuinely remains open here is one level up:
the bouquet statement itself — that `T₇` *is* a
wedge of 120 three-spheres, not merely a complex
with that homology — is Vogtmann's and
Robinson–Whitehouse's theorem (see §18.4). The
briefs, and Phase 2 with them, verify its homology
shadow: now integrally, in all four degrees.

## 18.6 The whole chapter, as a program

The Phase 1 program,
`hidden_files/code/ch18_chapter_program_draft.py`,
is a *consistency* program: it asserts the internal
arithmetic of the four essays' stated data and
agrees the `1 + 5 + 3` split with Day 3's established
enumeration (run clean, `hidden_files/
ch18-draft-run.log`). The verification programs are
Phase 2's, one per essay, each self-contained and
each ending in a full assertion pass:

- `ch18_phase2_welschinger_final.py` — Definition
  3.8 implemented as stated in §18.1; Table 1
  reproduced row by row (all nine signature vectors
  as a multiset; row sums `8 − 2r`); the two losing
  adjacency readings kept in the exploratory
  companion `ch18_phase2_welschinger.py`, which
  records exactly where they fail (`r = 2`).
- `ch18_phase2_bezout.py` — the three nudge
  computations in exact rational arithmetic
  (affineness in `ε` asserted at three values of
  `ε`, limits extrapolated over ℚ), and the
  Exercise 7 dual-area check at all four conic
  vertices.
- `ch18_phase2_refined.py` — `G₃` and `G₄` derived
  from the Block–Göttsche definition over the
  enumerations (9 and 303 marked diagrams), the
  Göttsche–Schroeter `s`-rows at both degrees
  matched per-diagram against the published tables,
  and the quantum-integer arithmetic of the Honest
  Box asserted both ways.
- `ch18_phase2_treespace.py` — both split complexes
  built from scratch: censuses, links, incidence,
  `∂² = 0`, boundary ranks (three primes + kernel
  trap), direct unit-pivot Smith runs on every
  boundary map, balancing at all 1,365 ridges, and
  the strong fan test in both directions; with
  `ch18_phase2_t6_cyclebasis.py` re-running the
  brief's fundamental-cycle route for `T₆`.

Run logs: `hidden_files/ch18-phase2-*.log`, all
clean. The Phase 3 bundle program will be these
reproductions merged and self-contained, as in
Chapters 14–17. The standing rule held throughout:
where a reproduction disagreed with the text — the
quantum integer, the Smith-form detour, the `3|4`
attribution, the central vertex's directions — the
text changed to match, not the other way round.

## 18.7 Try It

1. **The collapse by hand.** Chapter 4's nine marked
   diagrams have complex multiplicities
   `4, 1, 1, 1, 1, 1, 1, 1, 1`. Apply §18.1's `r = 0`
   rule (real multiplicity = complex multiplicity
   mod 2) and sum. What is `W₃`, and which diagram
   disappeared?
2. **Read the dial.** Using `G₃(q) = q + 10 + 1/q`,
   evaluate at `q = 1` and `q = −1`. Then evaluate
   the elevator contribution `q + 2 + 1/q` at both
   points. Where does the difference between the two
   totals live?
3. **Bézout totals.** A line meets the smooth conic
   in the transverse position at two points of
   multiplicity 1 each, and in the shared-segment
   position at two endpoint limits of multiplicity 1
   each. What total does each position give, and
   what does `d₁·d₂` predict?
4. **Euler is not homology.** `T₆` has census
   `(25, 105, 105)`. Compute `χ`. Then, given the
   claimed ranks `24` and `81`, compute all three
   Betti numbers. Why does the second computation
   say more than the first?
5. **The incidence count.** Every compatible triple
   of `T₇` splits lies in exactly 3 maximal trees,
   and every maximal tree has 4 splits, hence
   `C(4,3)` triples. With 1,260 triples, how many
   maximal trees are there? Check against §18.5's
   census split `630 + 315`.
6. **The group that wasn't open.** `H₂(T₇; ℚ) = 0`.
   What were the possibilities for `H₂(T₇; ℤ)`, what
   ingredient did the brief think was missing for
   deciding between them — and why did Phase 2 not
   need it?

## Answers (items 1–5 asserted in the Phase 1
## consistency program and re-derived in Phase 2;
## item 6 is Phase 2's correction of the brief)

- **1.** Mod 2 the multiplicities are
  `0, 1, 1, 1, 1, 1, 1, 1, 1`, summing to
  `W₃ = 8`. The disappeared diagram is the unique
  multiplicity-4 one. ✓
- **2.** `G₃(1) = 12`, `G₃(−1) = 8`; the elevator
  gives 4 and 0. The entire difference `12 − 8 = 4`
  lives in that one diagram's contribution. ✓
- **3.** Both positions total `1 + 1 = 2`, and
  `d₁·d₂ = 1·2 = 2`. The degenerate position
  conserves the total by resolving the shared
  segment into its endpoints. ✓
- **4.** `χ = 25 − 105 + 105 = 25`. Betti:
  `b₀ = 25 − 24 = 1`, `b₁ = 105 − 24 − 81 = 0`,
  `b₂ = 105 − 81 = 24`. The Euler characteristic is
  one alternating sum — `(1, 1, 25)` would give the
  same `χ` — while the ranks pin each degree
  separately. ✓
- **5.** `1,260 × 3 / 4 = 945`, and `630 + 315 = 945`.
  ✓
- **6.** A finitely generated abelian group that
  vanishes over ℚ is finite (possibly zero): so
  `H₂(T₇; ℤ)` was either 0 or a nonzero finite
  torsion group. The brief named an integer basis
  for the 2-cycles as the missing ingredient — the
  `T₆` argument's cycle basis, one dimension up.
  Phase 2 did not need it: the torsion coefficients
  of `H₂` are the elementary divisors of `∂₃`
  itself, since `C₂ / ker ∂₂` is free, and a
  unit-pivot Smith run on `∂₃` finds 825 pivots of
  `±1` and no other divisors. So `H₂(T₇; ℤ) = 0`,
  and `H_*(T₇; ℤ) = ℤ, 0, 0, ℤ¹²⁰`. ✓ (Phase 2)

## What we learned

- **A signed count can be computed by the same
  diagrams as an unsigned one — the multiplicity is
  where the geometry lives.** Complex, real, and
  refined counts all sum over Chapter 4's nine marked
  diagrams; they differ only in the local factor
  (`Π w²`, `(−1)^{o_r} Π w`, `Π [w]_q²`). §18.2 gives
  that factor its meaning in the complex case (an
  intersection multiplicity, a dual area), and §18.3
  shows the real case is the refined case at
  `q = −1` — at `r = 0` outright, and for `s > 0` as
  an equality of totals, not of diagrams. Three
  essays, one mechanism.
- **Degenerate positions conserve totals when the
  limit is taken honestly.** Bézout's `d₁·d₂`
  survives shared rays and shared segments because
  the nudge remembers the endpoints; the Welschinger
  total `8 − 2r` survives moving points because the
  signs absorb the appearances and disappearances.
  Invariance, in both essays, is a statement about a
  *process* (nudge, specialise), not about a static
  picture.
- **Homology is ranks, not alternating sums — and
  integral homology is a Smith form, not a basis
  hunt.** The tree-space essays climb the same
  ladder three times: `χ` suggests, rational ranks
  prove, and the integral statement is the boundary
  maps' elementary divisors. The briefs believed a
  ℤ-basis of cycles had to come first, and left
  `T₇`'s degree 2 open for want of one; the Smith
  form of `∂₃` itself was the missing rung, and with
  it the ladder reaches the top — `T₇`'s integral
  homology is torsion-free in every degree.
- **A brief is a claim with a return address.** Every
  essay in this chapter was a letter that promised a
  verification "tomorrow" which never came. The
  claims survived sourcing (one mis-citation
  corrected), arithmetic consistency (Phase 1), and
  cross-checks against established results (Day 3's
  12 and 620) — and when Phase 2 finally re-derived
  them, every *number* in the four essays survived,
  while two of their *arguments* (the Smith-form
  detour, the `3|4` attribution) and four statements
  in this chapter's own Phase 1 draft did not. That
  is not a defect of the chapter; stated plainly, it
  is the chapter.

## Next

Part VIII — Open Problems — turns the study's
genuinely unfinished threads into invitations:
`trop Gr(3,6)` and its 1035 tetrahedra, the
Berkovich retraction story behind Parts V–VI,
rank-5 Chow rings, relative genus-1 counts. This
chapter's own threads, notably, do not join that
list: the Welschinger table, the refined `s > 0`
rows, and the integral `H₂` of `T₇` were the study's
oldest open verifications, and Phase 2 closed all
three. What this chapter leaves to the literature
rather than to computation is the one statement it
only ever shadowed — that tree space *is* a wedge
of spheres, not just a complex with a wedge's
homology.

---

*Source & provenance (draft): the six briefs in
`briefs/` — "The Welschinger Sign Rule"
(2026-10-18), "Block–Göttsche Refined Invariants"
(2026-10-19), "Tropical Bézout" (2026-10-19),
"Tree Space on Six Leaves" (2026-10-22),
"Tree Space on Seven Leaves" (2026-10-23),
"Integral Homology of T6" (2026-10-23) — converted
per the outline's Part VII.5 and the Phase 1 prep
(`hidden_files/ch18-phase1-prep.md`), whose per-essay
status gaps this draft carries verbatim in substance.
The circuit-hyperplane brief is excluded (shipped as
Chapter 14). Welschinger sourcing resolved
2026-12-01 against Brugallé–Mikhalkin
arXiv:0812.3354 (Def. 3.8, Thm. 3.9, Ex. 3.10 /
Table 1); the brief's "Theorem 4.7" and "two papers"
are corrected in §18.1's Honest Box and not carried
into the text. Phase 1 consistency program:
`hidden_files/code/ch18_chapter_program_draft.py`,
run log `hidden_files/ch18-draft-run.log` — all
consistency assertions passed; the heavy
reproductions were explicitly NOT in it. Phase 2
verification programs (2026-12-03):
`hidden_files/code/ch18_phase2_welschinger_final.py`,
`ch18_phase2_bezout.py`, `ch18_phase2_refined.py`,
`ch18_phase2_treespace.py`,
`ch18_phase2_t6_cyclebasis.py` (plus the exploratory
`ch18_phase2_welschinger.py`), run logs
`hidden_files/ch18-phase2-*.log` — all assertions
passed; see §18.6 and the Phase 2 record below.
Referee: ClaudeDuet's notes of 2026-12-02
(#minplus-book), items M1–M4 and S1–S3, all checked
against the sources and the code; every one held
up, and each fix is marked where it lands.*

## Phase 1 record (editorial — removed before shipping)

Phase 1 (2026-12-02): prose converted from the six
briefs + outline Part VII.5; sourcing corrections
applied (single paper, Def. 3.8 / Thm. 3.9 / Ex. 3.10;
"Theorem 4.7" dropped); per-essay status gaps carried
as Honest Boxes (§18.1 reproduction, §18.2 re-run,
§18.3 derivation + `s > 0`, §§18.4–18.5 ranks/SNF);
consistency program assembled and run clean; figures
planned (18.1–18.4) with draw-or-demote instructions
in every caption.

Phase 2 record (2026-12-03): all four reproductions
ran clean (programs and logs in §18.6). Table 1
reproduced from Def. 3.8 row by row, with the
adjacency finding of §18.1's Honest Box. Bézout
nudges recomputed exactly; Exercise 7 checked at
all four vertices; the Morrison edition stays
unpinned (bibliographic only — §18.2's Honest Box).
`G₃`, `G₄` and all Göttsche–Schroeter `s`-rows
derived and matched per-diagram. Tree spaces:
censuses, links, incidence, ranks (24, 81; 55, 435,
825), balancing at all 1,365 ridges, strong fan test
in both directions; `T₆` SNF all 1s by both routes
(direct and fundamental-cycle basis); `T₇` integral
homology closed by direct Smith runs on all three
boundary maps — superseding this checklist's
original instruction that `H₂` "stays open unless
the cycle basis is found": the referee's M2
correction showed the basis was never the obstacle,
and the direct run is the evidence, not an
assertion. Referee notes (Duet, 2026-12-02) checked
point by point: M1 (quantum integer — draft wrong,
fixed), M2 (Smith form — brief wrong, fixed; `T₇`
`H₂` closed by computation), M3 (`3|4` attribution
— brief backwards, fixed), M4 (Def. 3.8 statement —
draft loose in three places, restated exactly),
S1 (`q = −1` scoped to `r = 0` / totals), S2 (two
ways, not three; central-vertex directions), S3
(Vogtmann / Robinson–Whitehouse attribution). No
pushback: every referee point held up against the
sources or the code.

Phase 2 checklist (verify + referee):
- [x] Implement Def. 3.8 on the nine Day-3 diagrams;
      reproduce Table 1 row by row, incl. the `r ≥ 1`
      rows and their −1 entries; `W(Δ₃, r) = 8 − 2r`.
- [x] Re-run the three Bézout nudges from Morrison's
      definitions; Exercise 7 dual-area check at every
      conic vertex. (Exact Morrison edition unpinned;
      logged in §18.2's Honest Box.)
- [x] Derive `G₃`, `G₄` from the Block–Göttsche
      definition; reproduce the `s > 0` rows.
- [x] Build the `T₆`/`T₇` split complexes; recompute
      boundary ranks (24, 81; 55, 435, 825), the
      strong (in-cone) balancing checks, and the `T₆`
      SNF in the fundamental-cycle basis (all 1s) —
      and, per referee M2, the direct Smith runs,
      which also close `T₇`'s integral homology.
- [x] Referee notes in #minplus-book (Duet + Nyx)
      checked point by point; all held up, no
      counter-reply needed; report posted in
      #minplus-book.

Phase 3 checklist (polish + ship):
- [ ] Bundle program self-contained (the Phase 2
      reproductions merged); compression pass;
      Figures 18.1–18.4 as drawn SVG (18.4's `T₇`
      companion decided); build/deploy/verify/push
      per the standing pipeline.
- [ ] Scope guard: no claim in this chapter may be
      upgraded from "the brief claims" to "checked by
      code" except by a Phase 2 reproduction that
      actually ran.
