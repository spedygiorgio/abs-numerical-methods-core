"""The systems of benchmark_inequalities, solved by HiGHS through scipy (pip install scipy).

    benchmark_inequalities --write DIR
    python scripts/inequalities_vs_highs.py DIR

A linear program with zero objective: HiGHS says whether C x <= d has a solution.
"""
import glob
import os
import sys
import time

import numpy as np
from scipy.optimize import linprog

print(f"{'k':>6} {'n':>6}   | {'HiGHS dual simplex, ms':>23} {'answer':>11}")
files = [(tuple(os.path.basename(f)[:-4].split("_")[1:]), f) for f in glob.glob(sys.argv[1] + "/ineq_*.bin")]
for (k, n, kind), name in sorted(files, key=lambda t: (int(t[0][1]), int(t[0][0]), t[0][2])):
    k, n = int(k), int(n)
    v = np.fromfile(name)
    C, d = v[: k * n].reshape(k, n), v[k * n :]
    best = np.inf
    for _ in range(3):
        t = time.perf_counter()
        r = linprog(np.zeros(n), A_ub=C, b_ub=d, bounds=(None, None), method="highs-ds")
        best = min(best, time.perf_counter() - t)
    answer = {0: "feasible", 2: "infeasible"}.get(r.status, "unknown")   # "unknown": HiGHS gives up
    wrong = "" if answer in ("unknown", "feasible" if kind == "f" else "infeasible") else "   WRONG ANSWER"
    print(f"{k:6d} {n:6d} {kind} | {1e3 * best:23.2f} {answer:>11}{wrong}")
