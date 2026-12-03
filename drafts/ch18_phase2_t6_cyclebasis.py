#!/usr/bin/env python3
"""Chapter 18 Phase 2 -- the brief's original T6 integral route:
fundamental-cycle basis of ker d_1 from a spanning tree of the
1-skeleton (81 non-tree edges -> 81 fundamental cycles), d_2
written in that basis, Smith form all 1s (checked by the same
unit-pivot elimination).  Companion to ch18_phase2_treespace.py,
whose direct-SNF run (referee M2) reaches the same conclusion:
H_*(T_6; Z) = Z, 0, Z^24, torsion-free."""
import importlib.util
import sys
from collections import defaultdict

spec = importlib.util.spec_from_file_location(
    "ts", "ch18_phase2_treespace.py")
ts = importlib.util.module_from_spec(spec)
sys.modules["ts"] = ts
# load without running main()
src = open("ch18_phase2_treespace.py").read().replace(
    'if __name__ == "__main__":\n    main()', "")
exec(compile(src, "ch18_phase2_treespace.py", "exec"), ts.__dict__)

sp = ts.splits(6)
faces, adj = ts.all_faces(sp, 6)
verts = faces[1]
edges = faces[2]
tris = faces[3]
edge_index = {e: i for i, e in enumerate(edges)}

# spanning tree of the 1-skeleton (BFS from vertex 0)
parent = {verts[0][0]: None}
tree_edges = set()
order = [verts[0][0]]
for v in order:
    for u in sorted(adj[v]):
        if u not in parent:
            parent[u] = v
            tree_edges.add(tuple(sorted((v, u))))
            order.append(u)
assert len(tree_edges) == 24 and len(parent) == 25
non_tree = [e for e in edges if e not in tree_edges]
assert len(non_tree) == 81

# fundamental cycle of a non-tree edge (a, b): path a->...->b in the
# tree (edges oriented by the sorted face order), plus the edge
# itself closing the cycle.  Cycle vector over the 105 edges.
def tree_path(a, b):
    def path_to_root(x):
        p = []
        while x is not None:
            p.append(x)
            x = parent[x]
        return p
    pa, pb = path_to_root(a), path_to_root(b)
    lca = next(x for x in pa if x in pb)
    up = pa[:pa.index(lca)]
    down = pb[:pb.index(lca)]
    return up + [lca] + down[::-1]

cycles = []  # list of dicts edge_index -> coeff
for (a, b) in non_tree:
    cyc = defaultdict(int)
    path = tree_path(a, b)
    # orient: traverse path a -> ... -> b, then the non-tree edge
    # from b back to a.  Edge (x, y) as a face is sorted; its
    # boundary orientation in d_1 is head - tail w.r.t. the path
    # direction handled by sign below.
    seq = list(zip(path, path[1:]))
    for (x, y) in seq:
        e = tuple(sorted((x, y)))
        cyc[edge_index[e]] += 1 if (x, y) == e else -1
    e = tuple(sorted((a, b)))
    # closing edge traversed b -> a
    cyc[edge_index[e]] += 1 if (b, a) == e else -1
    # normalize: the cycle's coefficient on its own non-tree edge
    # must be +1 for the triangular extraction below
    if cyc[edge_index[e]] == -1:
        cyc = defaultdict(int, {k: -v for k, v in cyc.items()})
    assert cyc[edge_index[e]] == 1
    cycles.append(dict(cyc))

# each fundamental cycle is in ker d_1: check with the boundary map
d1 = ts.boundary_matrix(edges, verts)
for cyc in cycles:
    acc = defaultdict(int)
    for ei, c in cyc.items():
        for r, v in d1.get(ei, {}).items() if False else []:
            pass
    # d1 as dict row->{col:val}: apply to cycle vector over columns
    out = defaultdict(int)
    for r, row in d1.items():
        s = sum(v * cyc.get(c, 0) for c, v in row.items())
        out[r] = s
    assert all(v == 0 for v in out.values())
print("81 fundamental cycles built; all lie in ker d_1")

# d_2 in the cycle basis: the coefficient of the fundamental cycle
# of a non-tree edge e in a cycle z is exactly z_e (the basis is
# triangular w.r.t. non-tree edges).  Build X (81 x 105) that way
# and verify B X = d_2 exactly, where B is the cycle basis matrix
# (105 edges x 81 cycles).
d2 = ts.boundary_matrix(tris, edges)
nt_pos = {edge_index[e]: k for k, e in enumerate(non_tree)}
X = defaultdict(dict)
for col, tri in enumerate(tris):
    # z = d_2 column as a vector over edges
    z = {}
    for r, row in d2.items():
        if col in row:
            z[r] = row[col]
    for e, k in nt_pos.items():
        if z.get(e, 0) != 0:
            X[k][col] = z[e]
# verify B X == d_2
prod = defaultdict(dict)
for r in range(len(edges)):
    acc = defaultdict(int)
    for k, cyc in enumerate(cycles):
        if r in cyc:
            for col, v in X.get(k, {}).items():
                acc[col] += cyc[r] * v
    for col, v in acc.items():
        if v != 0:
            prod[r][col] = v
assert prod == {r: dict(row) for r, row in d2.items()}, "BX != d2"
print("d_2 expressed in the fundamental-cycle basis; B X = d_2 "
      "verified entrywise")
piv = ts.unit_pivot_snf(X)
assert piv == 81, piv
print(f"unit-pivot SNF of d_2 in the cycle basis: {piv} pivots, "
      f"all +-1 -> H_1(T_6; Z) = ker d_1 / im d_2 = 0 exactly, "
      f"and H_*(T_6; Z) = Z, 0, Z^24 torsion-free")
print("ALL T6 CYCLE-BASIS ASSERTIONS PASSED")
