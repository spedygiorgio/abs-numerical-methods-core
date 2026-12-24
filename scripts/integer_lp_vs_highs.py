"""The integer linear programs of benchmark_integer_lp, solved by HiGHS through scipy (pip install scipy).

    benchmark_integer_lp write DIR
    python scripts/integer_lp_vs_highs.py DIR

max c'x, A x <= b, x integer without sign.  HiGHS works in floating point with tolerances, so its answer is rounded and checked
in exact arithmetic.  "same" counts the problems where both give the same optimum; "lower" those where HiGHS declares optimal a point
worse than ours, which satisfies the inequalities exactly.  HiGHS stops after LIMIT seconds.
"""
import statistics
import sys
import time

import numpy as np
import scipy
from scipy.optimize import Bounds, LinearConstraint, milp

LIMIT = 2
groups = {}
with open(sys.argv[1] + "/problems.txt") as f:
    lines = f.read().split("\n")
for head, body in zip(lines[0::2], lines[1::2]):
    m, n, size, value = head.split()
    m, n, body = int(m), int(n), body.split()
    numbers = [int(t) for t in body[:-1]]
    c, A, b = numbers[:n], [numbers[n + i * n:n + (i + 1) * n] for i in range(m)], numbers[n + m * n:]
    t = time.perf_counter()
    r = milp([-v for v in c], constraints=LinearConstraint(np.array(A, float), ub=np.array(b, float)), integrality=np.ones(n),
             bounds=Bounds(-np.inf, np.inf), options={"time_limit": LIMIT, "mip_rel_gap": 0})
    t = time.perf_counter() - t
    result = "no answer"
    if r.x is not None:
        x = [int(round(v)) for v in r.x]
        if any(sum(p * q for p, q in zip(row, x)) > d for row, d in zip(A, b)):
            result = "violated"
        elif r.status == 0 and value == "?":
            result = "optimal where ours stopped"
        elif r.status == 0:
            found = sum(p * q for p, q in zip(c, x))
            result = "same" if found == int(value) else "lower" if found < int(value) else "HIGHER"
        else:
            result = "stopped"
    groups.setdefault((m, n, int(size)), []).append((float(body[-1]), 1e3 * t, result))

print(f"HiGHS of scipy {scipy.__version__}, at most {LIMIT} s per problem; medians, ms\n")
print("   m    n  elements   ours      HiGHS   answers of HiGHS")
for (m, n, size), rows in groups.items():
    ours, highs, results = zip(*rows)
    count = ", ".join(f"{results.count(k)} {k}" for k in sorted(set(results)))
    print(f"{m:4d} {n:4d} {size:9d} {statistics.median(ours):7.2f} {statistics.median(highs):9.2f}   {count}")
