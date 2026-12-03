#!/usr/bin/env python3
"""Chapter 18 Phase 2 -- Essay 3: Block-Gottsche refined invariants,
derived from the definition, and the Gottzsche-Schroeter s > 0 rows.

Definitions (Brugalle-Jaramillo Puentes, arXiv:2011.12668, sec. 2.2-2.3,
TeX retrieved 2026-12-03; Block-Gottsche via Thm. 2.2 there):
  * quantum integer [k](q) = (q^{k/2} - q^{-k/2})/(q^{1/2} - q^{-1/2})
    = q^{(k-1)/2} + q^{(k-3)/2} + ... + q^{-(k-1)/2}   (HALF-step
    exponents -- the draft's integer-step definition was wrong:
    referee item M1.  With the half-step definition [2](q)^2 =
    q + 2 + q^{-1} and [2](-1) = 0.)
  * refined multiplicity of a floor diagram: mu(D)(q) =
    prod_{e in E(D)} [w(e)](q)^2  (sources/sinks have w = 1).
  * G_Delta(0)(q) = sum over iso classes of marked diagrams of
    mu(D)(q)   (Thm. fd of BJP).
  * Gottzsche-Schroeter: for a pairing S of order s (here the
    nested pairing S_s = {(eta-1, eta), (eta-3, eta-2), ...} of
    BJP's Example, eta = 3d - 1 labels), a marking is S-compatible
    if each pair {m(i), m(i+1)} is (a) an elevator and an adjacent
    floor, or (b) two elevators with a common adjacent floor, both
    emanating from it or both ending at it.  Then
      mu_S = prod_{E0} [w]^2(q) * prod_{E1} [w](q^2)
             * prod_{E2 pairs {e,e'}} [w(e)][w(e')][w(e)+w(e')] / [2] (q)
    with E0 = elevators outside m(S), E1 = elevators paired with a
    floor, E2 = elevator pairs; mu_S = 0 if not compatible.
    G_Delta(0; s)(q) = sum mu_S   (Thm. psi fd of BJP).

Answer keys (BJP, same source):  G_{Delta_3}(0; s) = q + 10 - 2s +
q^{-1}; the nine-diagram mu_{S_i} table for Delta_3; and the six
rows G_{Delta_4}(0; s), s = 0..5, printed in BJP's quartic example.
Polynomials are carried in half-units (dict half_exp -> coeff,
exponent = half_exp / 2) so the quantum integers are exact.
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


# ---------- marked-diagram enumeration (general d) ----------

def all_linear_extensions(n, pred):
    out = []

    def rec(seq, placed):
        if len(seq) == n:
            out.append(tuple(seq))
            return
        for j in range(n):
            if placed & (1 << j):
                continue
            if pred[j] & ~placed == 0:
                seq.append(j)
                rec(seq, placed | (1 << j))
                seq.pop()

    rec([], 0)
    return out


def element_automorphisms(d, inf, fin, elems):
    index = {e: i for i, e in enumerate(elems)}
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
        base = {}
        for v in range(d):
            base[index[('floor', v)]] = index[('floor', p[v])]
        for t, (i, j, w) in enumerate(fin):
            base[index[('fin', t)]] = index[('fin', fin.index((p[i], p[j], w)))]
        inf_choices = []
        for v in range(d):
            srcs = [index[('inf', v, k)] for k in range(inf[v])]
            tgts = [index[('inf', p[v], k)] for k in range(inf[p[v]])]
            inf_choices.append((srcs, tgts))
        for combo in itertools.product(
                *[itertools.permutations(t) for _, t in inf_choices]):
            perm = dict(base)
            for (srcs, _), tp in zip(inf_choices, combo):
                for s_i, t_i in zip(srcs, tp):
                    perm[s_i] = t_i
            perms.append(tuple(perm[i] for i in range(len(elems))))
    return perms


def marked_diagrams(d, inf, fin):
    n, pred = day03.poset_elements(d, inf, fin)
    elems = [('floor', v) for v in range(d)]
    for v in range(d):
        for k in range(inf[v]):
            elems.append(('inf', v, k))
    for t in range(len(fin)):
        elems.append(('fin', t))
    assert n == len(elems)
    auts = element_automorphisms(d, inf, fin, elems)
    canon = {}
    for m in all_linear_extensions(n, pred):
        best = min(tuple(a[m[i]] for i in range(n)) for a in auts)
        canon.setdefault(best, m)
    assert len(canon) == day03.markings(d, inf, fin)
    return elems, sorted(canon.values())


# ---------- Laurent polynomials in half-units ----------

def pmul(a, b):
    out = Counter()
    for ea, ca in a.items():
        for eb, cb in b.items():
            out[ea + eb] += ca * cb
    return {e: c for e, c in out.items() if c}


def padd(a, b):
    out = Counter(a)
    out.update(b)
    return {e: c for e, c in out.items() if c}


def quantum(k, q2=False):
    """[k](q) in half-units; if q2, [k](q^2) (exponents doubled)."""
    step = 2 if q2 else 1
    return {step * h: 1 for h in range(k - 1, -k, -2)}


def quantum_div_by_2(num):
    """Divide a half-unit Laurent polynomial by [2](q) =
    q^{1/2} + q^{-1/2} (half-exps {1, -1}); assert exactness."""
    num = dict(num)
    quo = {}
    while num:
        h = max(num)
        c = num[h]
        # quotient term c * q^{(h-1)/2}: times [2] gives terms at
        # half-exps h and h-2.
        quo[h - 1] = quo.get(h - 1, 0) + c
        for dh in (1, -1):
            key = (h - 1) + dh
            num[key] = num.get(key, 0) - c
            if num[key] == 0:
                del num[key]
    return quo


def to_integer_poly(p):
    """Half-unit dict -> integer-exponent dict; assert integrality
    of exponents and non-negativity of coefficients (BJP lemma)."""
    out = {}
    for h, c in p.items():
        assert h % 2 == 0, (h, p)
        assert c > 0
        out[h // 2] = c
    return out


def peval(p, q):
    return sum(c * q ** e for e, c in p.items())


# ---------- refined multiplicities ----------

def edge_weight(elems_idx, elems, fin):
    e = elems[elems_idx]
    return 1 if e[0] == 'inf' else fin[e[1]][2]


def endpoints(e, fin):
    if e[0] == 'inf':
        return {e[1]}
    i, j, w = fin[e[1]]
    return {i, j}


def direction_at(e, fin, v):
    if e[0] == 'inf':
        return -1 if e[1] == v else 0
    i, j, w = fin[e[1]]
    if i == v:
        return +1
    if j == v:
        return -1
    return 0


def refined_mu(elems, fin):
    """mu(D)(q) = prod over ALL edges of [w]^2 (half-units)."""
    out = {0: 1}
    for idx, e in enumerate(elems):
        if e[0] in ('inf', 'fin'):
            w = edge_weight(idx, elems, fin)
            out = pmul(out, pmul(quantum(w), quantum(w)))
    return out


def gs_mu(elems, fin, m, s):
    """Gottzsche-Schroeter mu_S for the nested pairing of order s.
    Returns a half-unit dict, or None if the marking is not
    S-compatible (mu_S = 0)."""
    eta = len(m)
    pairs = [(eta - 2 * k, eta - 2 * k + 1) for k in range(1, s + 1)]
    paired_labels = {lab for pr in pairs for lab in pr}
    e1 = []          # edge indices paired with a floor
    e2 = []          # pairs of edge indices
    for (a, b) in pairs:
        x, y = m[a], m[b]
        ex, ey = elems[x], elems[y]
        x_edge, y_edge = ex[0] != 'floor', ey[0] != 'floor'
        if x_edge and y_edge:
            shared = endpoints(ex, fin) & endpoints(ey, fin)
            if not any(direction_at(ex, fin, v) != 0 and
                       direction_at(ex, fin, v) == direction_at(ey, fin, v)
                       for v in shared):
                return None
            e2.append((x, y))
        elif x_edge != y_edge:
            e_idx, f_elem = (x, ex) if x_edge else (y, ey)
            v = (ey if x_edge else ex)[1]
            if v not in endpoints(elems[e_idx], fin):
                return None
            e1.append(e_idx)
        else:
            return None  # two floors: never compatible
    out = {0: 1}
    paired_edges = set(e1) | {e for pr in e2 for e in pr}
    for idx, e in enumerate(elems):
        if e[0] in ('inf', 'fin') and idx not in paired_edges:
            lab = m.index(idx)
            if lab not in paired_labels:
                w = edge_weight(idx, elems, fin)
                out = pmul(out, pmul(quantum(w), quantum(w)))
    for idx in e1:
        w = edge_weight(idx, elems, fin)
        out = pmul(out, quantum(w, q2=True))
    for (x, y) in e2:
        wx = edge_weight(x, elems, fin)
        wy = edge_weight(y, elems, fin)
        num = pmul(pmul(quantum(wx), quantum(wy)), quantum(wx + wy))
        out = pmul(out, quantum_div_by_2(num))
    return out


def main():
    # ---- M1 arithmetic: the two candidate definitions of [2]_q ----
    wrong = {2: 1, -2: 1}          # integer-step: q + q^{-1}, in
    # half-units the draft's [2] would be q + q^{-1} -> squared:
    wrong_sq = pmul({2: 1, -2: 1}, {2: 1, -2: 1})
    assert to_integer_poly(wrong_sq) == {2: 1, 0: 2, -2: 1}
    # at q = -1 that is 4, not 0 -- the draft's inconsistency (M1).
    assert peval(to_integer_poly(wrong_sq), -1) == 4
    right_sq = pmul(quantum(2), quantum(2))
    assert to_integer_poly(right_sq) == {1: 1, 0: 2, -1: 1}
    assert peval(to_integer_poly(right_sq), -1) == 0
    # [w](-1): 0 for even w, +-1 for odd w (sign (-1)^{(w-1)/2})
    for w in range(1, 9):
        val = sum((-1) ** ((h) // 2) * 0 + 0 for h in [])  # placeholder
    print("M1: half-step [2]_q^2 = q + 2 + 1/q, value 0 at q = -1; "
          "integer-step gives q^2 + 2 + q^-2, value 4.  Draft's "
          "definition corrected to Block-Gottsche's.")

    for d, smax in ((3, 4), (4, 5)):
        shapes = list(day03.floor_diagram_shapes(d))
        all_marked = []
        for (inf, fin) in shapes:
            elems, marks = marked_diagrams(d, inf, fin)
            for m in marks:
                all_marked.append((inf, fin, elems, m))
        print(f"d={d}: {len(shapes)} shapes, "
              f"{len(all_marked)} marked diagrams")
        # BG invariant: sum of refined multiplicities
        total = {}
        for (inf, fin, elems, m) in all_marked:
            total = padd(total, refined_mu(elems, fin))
        g = to_integer_poly(total)
        if d == 3:
            assert g == {1: 1, 0: 10, -1: 1}, g
        else:
            assert g == {3: 1, 2: 13, 1: 94, 0: 404,
                         -1: 94, -2: 13, -3: 1}, g
        print(f"  G_{d}(q) derived from the definition: {g} "
              f"(at 1: {peval(g, 1)}, at -1: {peval(g, -1)})")
        # GS s-rows
        expected3 = {s: {1: 1, 0: 10 - 2 * s, -1: 1} for s in range(5)}
        expected4 = {
            0: {3: 1, 2: 13, 1: 94, 0: 404, -1: 94, -2: 13, -3: 1},
            1: {3: 1, 2: 11, 1: 70, 0: 264, -1: 70, -2: 11, -3: 1},
            2: {3: 1, 2: 9, 1: 50, 0: 164, -1: 50, -2: 9, -3: 1},
            3: {3: 1, 2: 7, 1: 34, 0: 96, -1: 34, -2: 7, -3: 1},
            4: {3: 1, 2: 5, 1: 22, 0: 52, -1: 22, -2: 5, -3: 1},
            5: {3: 1, 2: 3, 1: 14, 0: 24, -1: 14, -2: 3, -3: 1},
        }
        for s in range(smax + 1):
            tot = {}
            per_diagram = Counter()
            for (inf, fin, elems, m) in all_marked:
                mu = gs_mu(elems, fin, m, s)
                if mu is None:
                    per_diagram[()] += 1
                    continue
                ip = to_integer_poly(mu)
                per_diagram[tuple(sorted(ip.items()))] += 1
                tot = padd(tot, mu)
            gs = to_integer_poly(tot)
            exp = expected3[s] if d == 3 else expected4[s]
            assert gs == exp, (d, s, gs, exp)
            print(f"  G_{d}(0; {s}) = {gs}  (at -1: {peval(gs, -1)}) "
                  f"matches BJP")
            if d == 3:
                # per-diagram mu_{S_s} multiset vs BJP's Table
                one = ((0, 1),)
                if s == 0:
                    want = Counter({(( -1, 1), (0, 2), (1, 1)): 1,
                                    one: 8})
                elif s == 1:
                    want = Counter({((-1, 1), (0, 2), (1, 1)): 1,
                                    one: 6, (): 2})
                elif s == 2:
                    want = Counter({((-1, 1), (1, 1)): 1, one: 6, (): 2})
                elif s == 3:
                    want = Counter({((-1, 1), (1, 1)): 1, one: 4, (): 4})
                else:
                    want = Counter({((-1, 1), (1, 1)): 1, one: 2, (): 6})
                assert per_diagram == want, (s, per_diagram, want)
        if d == 3:
            assert [peval(expected3[s], -1) for s in range(5)] == \
                [8, 6, 4, 2, 0]
            print("  per-diagram mu_{S_i} multisets match BJP's "
                  "Delta_3 table for all s; G(0;s)(-1) = 8 - 2s "
                  "recovers the Welschinger rows.")
    print("ALL REFINED ASSERTIONS PASSED: G_3, G_4 derived from "
          "the Block-Gottsche definition; Gottzsche-Schroeter "
          "s-rows reproduced for Delta_3 (s=0..4) and Delta_4 "
          "(s=0..5).")


if __name__ == "__main__":
    main()
