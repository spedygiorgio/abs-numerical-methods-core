"""Compare absla::solve_qp with quadprog (Goldfarb-Idnani code of B. Turlach, `pip install quadprog`).

    build/benchmark_active_set DIR          # writes DIR/qp0.bin, qp1.bin, ...
    python scripts/qp_vs_quadprog.py DIR

For each quadratic program: time of the two codes, difference of the solutions, objective values.
The objective is divided by the largest eigenvalue of G before calling quadprog. Without this, on the
problem with cond(G) = 1e10 quadprog stops at a point with 88 active constraints (the optimum has 97)
and an objective 2.3% too high; with it the two codes agree. absla does not need the scaling.

Both codes run on one core. quadprog does not check redundancy or return an Abaffian; it is the same
mathematical method, written in C with hand-made loops.
"""
import glob
import sys
import time

import numpy as np
import quadprog

print(f"{'n':>5} {'rows':>5} | {'absla ms':>9} {'quadprog ms':>12} | {'|dx|/|x|':>9} {'df/|f|':>9}")
for name in sorted(glob.glob(sys.argv[1] + "/qp*.bin")):
    data = np.fromfile(name)
    n, m, ours = int(data[0]), int(data[1]), data[2]
    sizes = [n * n, n, m * n, m, n]
    G, g, A, b, x = np.split(data[3:], np.cumsum(sizes)[:-1])
    G, A = G.reshape(n, n), A.reshape(m, n)
    scale = 1 / np.linalg.eigvalsh(G)[-1]
    best = np.inf
    for _ in range(5):
        start = time.perf_counter()
        y = quadprog.solve_qp(G * scale, -g * scale, A.T, b)[0]     # quadprog minimises 1/2 x'Gx - a'x
        best = min(best, time.perf_counter() - start)
    f = [0.5 * v @ G @ v + g @ v for v in (x, y)]
    print(f"{n:5d} {m:5d} | {1e3 * ours:9.2f} {1e3 * best:12.2f} | "
          f"{np.linalg.norm(x - y) / np.linalg.norm(y):9.1e} {(f[0] - f[1]) / abs(f[1]):9.1e}")
