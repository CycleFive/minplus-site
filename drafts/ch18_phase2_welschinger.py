#!/usr/bin/env python3
"""Chapter 18 Phase 2 -- Essay 1: implement Brugalle-Mikhalkin Def. 3.8
(arXiv:0812.3354, sec. 3.2) on the nine marked floor diagrams of
Delta_3 and reproduce Table 1 (Ex. 3.10) row by row.

The paper's text (FD2.tex, retrieved from arXiv 2026-12-03):
  - s = Card(boundary Delta_3 cap Z^2) + g - 1 = 9 - 1 = 8 labels.
  - {i, i+1} is an r-pair if i = s - 2k + 1 for some 1 <= k <= r.
  - Im(m, r) = union of the r-pairs {i, i+1} with m(i) NOT adjacent
    to m(i+1).
  - rho_{m,r} swaps i <-> i+1 on pairs contained in Im(m, r), fixes
    all other labels.
  - o_r = half the number of vertices v of D in m(Im(m, r)) with odd
    divergence div(v).
  - A = Edge(D) \\ m({1, ..., s - 2r}).
  - (D, m) is r-real iff (D, m) and (D, m o rho_{m,r}) are equivalent
    (isomorphic as marked diagrams: some phi in Aut(D) has
    phi(m(i)) = m(rho(i)) for all i -- cf. the isomorphism definition
    m' = phi o m in Brugalle-Jaramillo Puentes, arXiv:2011.12668).
  - mu^R_r = (-1)^{o_r} prod_{e in A} w(e) if every even-weight edge
    contains a point of m(Im(m, r)); else 0.  Also 0 if not r-real.

Two phrases are not glossed in the paper and are decided here BY
Table 1 (the answer key), trying the natural readings:
  * "adjacent" for two elements (floor / edge) of the diagram:
      incidence : floor ~ its incident edges only;
      closure   : incidence + two edges sharing an endpoint floor;
      gs        : incidence + two edges sharing a floor and both
                  incoming to it or both outgoing from it.
  * an even edge "contains a point of m(Im)":
      self      : the edge itself lies in m(Im);
      endpoints : the edge or one of its endpoint floors lies in
                  m(Im).
Whichever combination reproduces Table 1's nine signature vectors
exactly is the reading the chapter will state.
"""
import importlib.util
import itertools
import sys
from collections import Counter

spec = importlib.util.spec_from_file_location(
    "day03", "day03_floor_diagrams.py")
day03 = importlib.util.module_from_spec(spec)
sys.modules["day03"] = day03
spec.loader.exec_module(day03)

S = 8  # labels 1..8

# Table 1 of arXiv:0812.3354 (Ex. 3.10), columns Cubic1..Cubic9:
# signature of a marked diagram = (muR_0, ..., muR_4).
TABLE1 = [
    (0, 0, 0, 0, 0),        # Cubic1: mu^C = 4
    (1, 1, 1, 1, 1),        # Cubic2
    (1, 1, 1, 0, 0),        # Cubic3
    (1, 1, 1, 0, 0),        # Cubic4
    (1, 1, 1, 1, 0),        # Cubic5
    (1, 1, 1, 1, 0),        # Cubic6
    (1, 0, -1, -1, -1),     # Cubic7
    (1, 0, -1, -1, -1),     # Cubic8
    (1, 1, 1, 1, 1),        # Cubic9
]
TABLE_MU_C = [4, 1, 1, 1, 1, 1, 1, 1, 1]


def all_linear_extensions(n, pred):
    """Yield every linear extension as a tuple seq with seq[label] =
    element index (label 0-based).  Predecessors come earlier."""
    out = []

    def rec(seq, used, placed_mask):
        if len(seq) == n:
            out.append(tuple(seq))
            return
        for j in range(n):
            if used & (1 << j):
                continue
            if pred[j] & ~placed_mask == 0:
                seq.append(j)
                rec(seq, used | (1 << j), placed_mask | (1 << j))
                seq.pop()

    rec([], 0, 0)
    return out


def element_automorphisms(d, inf, fin, elems):
    """Aut(D) as a list of permutations of element indices.

    A floor permutation p is allowed if it preserves inf counts and
    the weighted finite-edge relation (as in day03.automorphism_count,
    but here we need the action itself).  Identical infinite edges at
    one floor may also be permuted.
    """
    index = {}
    for idx, e in enumerate(elems):
        index[e] = idx
    wmat = [[0] * d for _ in range(d)]
    for (i, j, w) in fin:
        wmat[i][j] = w
    perms = []
    for p in itertools.permutations(range(d)):
        if any(inf[v] != inf[p[v]] for v in range(d)):
            continue
        if any(wmat[i][j] != wmat[p[i]][p[j]]
               for i in range(d) for j in range(d)):
            continue
        # action on floors and finite edges is forced by p; infinite
        # edges at floor v go to infinite edges at floor p[v], with an
        # arbitrary bijection among the identical copies.
        base = {}
        for v in range(d):
            base[index[('floor', v)]] = index[('floor', p[v])]
        for t, (i, j, w) in enumerate(fin):
            # find the finite edge (p[i], p[j], w) in fin
            t2 = fin.index((p[i], p[j], w))
            base[index[('fin', t)]] = index[('fin', t2)]
        inf_choices = []
        ok = True
        for v in range(d):
            srcs = [index[('inf', v, k)] for k in range(inf[v])]
            tgts = [index[('inf', p[v], k)] for k in range(inf[p[v]])]
            if len(srcs) != len(tgts):
                ok = False
                break
            inf_choices.append((srcs, tgts))
        if not ok:
            continue
        for combo in itertools.product(
                *[itertools.permutations(t) for _, t in inf_choices]):
            perm = dict(base)
            for (srcs, _), tgt_perm in zip(inf_choices, combo):
                for s_idx, t_idx in zip(srcs, tgt_perm):
                    perm[s_idx] = t_idx
            perms.append(tuple(perm[i] for i in range(len(elems))))
    return perms


def marked_diagrams(d, inf, fin):
    """Distinct marked diagrams (D, m) up to isomorphism: canonical
    representatives of the Aut(D)-orbits on linear extensions."""
    n, pred = day03.poset_elements(d, inf, fin)
    elems = []
    # rebuild the element list in the same order as poset_elements
    for v in range(d):
        elems.append(('floor', v))
    for v in range(d):
        for k in range(inf[v]):
            elems.append(('inf', v, k))
    for t in range(len(fin)):
        elems.append(('fin', t))
    assert n == len(elems) == S
    auts = element_automorphisms(d, inf, fin, elems)
    les = all_linear_extensions(n, pred)
    canon = {}
    for m in les:
        best = min(tuple(auts[k][m[i]] for i in range(n))
                   for k in range(len(auts)))
        # the min over the orbit, computed elementwise on the tuple
        best = min(tuple(a[m[i]] for i in range(n)) for a in auts)
        canon.setdefault(best, m)
    return elems, auts, sorted(canon.values())


def adjacency_matrix(elems, inf, fin, variant):
    """adj[x][y] for distinct elements x, y (symmetric)."""
    n = len(elems)
    adj = [[False] * n for _ in range(n)]

    def endpoints(e):
        kind = e[0]
        if kind == 'inf':
            return {e[1]}
        if kind == 'fin':
            i, j, w = fin[e[1]]
            return {i, j}
        return set()

    def direction_at(e, v):
        """+1 if e is outgoing from floor v, -1 if incoming, 0 else."""
        if e[0] == 'inf':
            return -1 if e[1] == v else 0  # infinity edge enters v
        i, j, w = fin[e[1]]
        if i == v:
            return +1
        if j == v:
            return -1
        return 0

    for x in range(n):
        for y in range(x + 1, n):
            ex, ey = elems[x], elems[y]
            a = False
            if ex[0] == 'floor' and ey[0] != 'floor':
                a = ex[1] in endpoints(ey)
            elif ey[0] == 'floor' and ex[0] != 'floor':
                a = ey[1] in endpoints(ex)
            elif ex[0] != 'floor' and ey[0] != 'floor':
                shared = endpoints(ex) & endpoints(ey)
                if variant == 'closure':
                    a = bool(shared)
                elif variant == 'gs':
                    a = any(direction_at(ex, v) != 0 and
                            direction_at(ex, v) == direction_at(ey, v)
                            for v in shared)
                elif variant == 'incidence':
                    a = False
            if variant in ('closure+',) and ex[0] == 'floor' \
                    and ey[0] == 'floor':
                a = any({ex[1], ey[1]} == endpoints(e)
                        for e in elems if e[0] == 'fin')
            adj[x][y] = adj[y][x] = a
    return adj


def real_multiplicities(d, inf, fin, elems, auts, m, adj, even_variant):
    """Return (muR_0..muR_4) for one marked diagram, per Def. 3.8."""
    label_of = [None] * len(elems)
    for lab, e in enumerate(m):
        label_of[e] = lab  # 0-based labels
    # divergence of each floor (in - out), from the diagram itself
    div = {}
    for v in range(d):
        inw = inf[v] + sum(w for (i, j, w) in fin if j == v)
        outw = sum(w for (i, j, w) in fin if i == v)
        div[v] = inw - outw
    weights = {}
    for idx, e in enumerate(elems):
        if e[0] == 'inf':
            weights[idx] = 1
        elif e[0] == 'fin':
            weights[idx] = fin[e[1]][2]
    out = []
    for r in range(5):
        # r-pairs (0-based label pairs): (6,7), (4,5), (2,3), (0,1)
        pairs = [(S - 2 * k, S - 2 * k + 1) for k in range(1, r + 1)]
        im_labels = set()
        for (a, b) in pairs:
            if not adj[m[a]][m[b]]:
                im_labels.add(a)
                im_labels.add(b)
        # rho on labels
        rho = list(range(S))
        for (a, b) in pairs:
            if a in im_labels:
                rho[a], rho[b] = b, a
        # r-real: some automorphism phi has phi(m(i)) = m(rho(i))
        r_real = any(all(a_perm[m[i]] == m[rho[i]] for i in range(S))
                     for a_perm in auts)
        if not r_real:
            out.append(0)
            continue
        # o_r
        odd_floors = [m[lab] for lab in im_labels
                      if elems[m[lab]][0] == 'floor'
                      and div[elems[m[lab]][1]] % 2 == 1]
        assert len(odd_floors) % 2 == 0, (m, r, odd_floors)
        o_r = len(odd_floors) // 2
        # A = edges whose label is > s - 2r (0-based: label >= S - 2r)
        prod = 1
        for idx, e in enumerate(elems):
            if e[0] in ('inf', 'fin') and label_of[idx] >= S - 2 * r:
                prod *= weights[idx]
        # even-edge condition
        im_elems = {m[lab] for lab in im_labels}
        ok = True
        for idx, e in enumerate(elems):
            if e[0] == 'fin' and weights[idx] % 2 == 0:
                if even_variant == 'self':
                    holds = idx in im_elems
                else:  # endpoints
                    i, j, w = fin[e[1]]
                    holds = idx in im_elems or any(
                        elems.index(('floor', v)) in im_elems
                        for v in (i, j))
                if not holds:
                    ok = False
        out.append(((-1) ** o_r) * prod if ok else 0)
    return tuple(out)


def main():
    shapes = list(day03.floor_diagram_shapes(3))
    print(f"shapes: {len(shapes)}")
    all_marked = []
    for (inf, fin) in shapes:
        elems, auts, marks = marked_diagrams(3, inf, fin)
        mu_c = day03.multiplicity(fin)
        mk = day03.markings(3, inf, fin)
        print(f"  inf={inf} fin={fin} mu^C={mu_c} markings={mk} "
              f"distinct marked diagrams={len(marks)}")
        assert len(marks) == mk
        for m in marks:
            all_marked.append((inf, fin, elems, auts, m, mu_c))
    assert len(all_marked) == 9
    assert sorted(x[5] for x in all_marked) == sorted(TABLE_MU_C)

    for variant in ('incidence', 'closure', 'gs', 'closure+'):
        for even_variant in ('self', 'endpoints'):
            sigs = []
            for (inf, fin, elems, auts, m, mu_c) in all_marked:
                adj = adjacency_matrix(elems, inf, fin, variant)
                sigs.append(real_multiplicities(
                    3, inf, fin, elems, auts, m, adj, even_variant))
            match = Counter(sigs) == Counter(TABLE1)
            rows = [sum(s[r] for s in sigs) for r in range(5)]
            print(f"adjacency={variant:10s} even={even_variant:9s} "
                  f"rows={rows} signatures match Table 1: {match}")
            if match:
                print("  *** READING FOUND ***")
                for s in sorted(sigs):
                    print(f"    {s}")
    print("done")


if __name__ == "__main__":
    main()
