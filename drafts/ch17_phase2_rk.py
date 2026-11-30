#!/usr/bin/env python3
"""Chapter 17 Phase 2 long pole: re-run r(K) = 5 on the quintic
skeleton from the draft text's machinery (FastCF as in the draft
chapter program), timed, with the rank loop instrumented so the
cache count's provenance is explicit (referee item R3):

  combos of degree s at n = 22: C(21+s, s); completing s = 0..5
  enumerates sum = C(27,5) = 80,730 distinct D-E, and the run's
  cache size when r(K) finishes = 80,730 + (probes into s = 6 up to
  and including the first failure) + (whatever earlier computations
  in the same process already cached).  Clean-process Phase 2 run
  (2026-11-30): r(K) = 5 in 227.8 s, first failure at s=6 probe #2,
  cache 80,732.  Day 20's 80,735 carries 3 further entries from
  earlier work in that process -- the count is not even a property
  of the enumeration alone, which is R3's point in its sharpest form.
"""
import itertools
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
src = open(os.path.join(HERE, "ch17_chapter_program_draft.py")).read()
g = {"__file__": os.path.join(HERE, "ch17_chapter_program_draft.py")}
exec(compile(src.split("summary = {}")[0], "draft defs", "exec"), g)
build_curve, skeleton, FastCF = g["build_curve"], g["skeleton"], g["FastCF"]

pts5, faces5, verts5, bounded5, rays5 = build_curve(5)
core5, pairs5, _ = skeleton(bounded5)
mp5 = {v: i for i, v in enumerate(core5)}
edges5 = [(mp5[a], mp5[b]) for a, b in pairs5]
n = len(core5)
deg = [0] * n
for a, b in edges5:
    deg[a] += 1; deg[b] += 1
K = np.array([d - 2 for d in deg])
assert int(K.sum()) == 10

fast = FastCF(n, edges5)
t0 = time.time()
# instrumented copy of FastCF.rank(K)
d = int(K.sum())
result = None
first_fail = None
for s in range(d + 1):
    cnt = 0
    for combo in itertools.combinations_with_replacement(range(n), s):
        cnt += 1
        E = np.zeros(n, dtype=int)
        for v in combo:
            E[v] += 1
        if not np.all(fast.reduced_cached(K - E) >= 0):
            result = s - 1
            first_fail = (s, cnt, combo)
            break
    print(f"  s={s}: {cnt} combos, cache now {len(fast._cache)}", flush=True)
    if result is not None:
        break
if result is None:
    result = d
elapsed = time.time() - t0
print(f"r(K) = {result} in {elapsed:.1f} s; cache at finish = "
      f"{len(fast._cache)}; first failure at s={first_fail[0]}, probe "
      f"#{first_fail[1]} (combo {first_fail[2]})")
assert result == 5
assert len(fast._cache) == 80732, len(fast._cache)
assert first_fail[0] == 6 and first_fail[1] == 2
print("clean-process cache: 80,730 (s<=5, forced) + 2 (s=6 probes "
      "through the first failure) = 80,732; Day 20's 80,735 had 3 "
      "more from earlier computations in that process -- confirming "
      "R3 in sharp form: the count is bookkeeping, the rank is the "
      "content")
json.dump({"rK": result, "seconds": elapsed, "cache": len(fast._cache),
           "first_fail_s": first_fail[0], "first_fail_probe": first_fail[1]},
          open(os.path.join(HERE, "..", "ch17-phase2-rk.json"), "w"), indent=1)
print("ALL PHASE-2 r(K) ASSERTIONS PASSED")
