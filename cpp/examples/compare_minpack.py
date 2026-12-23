"""MINPACK hybrj (through SciPy) on the problems of nonlinear_hard_problems.hpp.

The term of comparison for `benchmark_nonlinear_robust`: hybrj is Powell's hybrid method (Newton
and gradient steps in a trust region, Broyden updates between Jacobians), the usual solver of
nonlinear systems.  The problems are transcribed here a second time, independently of the C++ code,
so that this file is also a check of those formulas (option --values prints F(x0 + 0.1)).

    python3 compare_minpack.py            table of successes, x0 x {1, 10, 100}
    python3 compare_minpack.py --values   values for the C++ test
    python3 compare_minpack.py --starts FILE   the random starting points of part 2 of the benchmark,
                                          written by  benchmark_nonlinear_robust starts > FILE

"solved" means max |f_i| <= 1e-10 at the point returned, the same rule used for the ABS codes.
"""
import sys

import numpy as np
from scipy.optimize import root


def rosenbrock(x):
    return np.array([1 - x[0], 10 * (x[1] - x[0] ** 2)])


def powell_singular(x):
    return np.array([x[0] + 10 * x[1], 5 ** 0.5 * (x[2] - x[3]), (x[1] - 2 * x[2]) ** 2,
                     10 ** 0.5 * (x[0] - x[3]) ** 2])


def powell_bad(x):
    return np.array([1e4 * x[0] * x[1] - 1, np.exp(-x[0]) + np.exp(-x[1]) - 1.0001])


def wood(x):
    a, b = x[1] - x[0] ** 2, x[3] - x[2] ** 2
    return np.array([-200 * x[0] * a - (1 - x[0]), 200 * a + 20.2 * (x[1] - 1) + 19.8 * (x[3] - 1),
                     -180 * x[2] * b - (1 - x[2]), 180 * b + 20.2 * (x[3] - 1) + 19.8 * (x[1] - 1)])


def helical(x):
    turn = np.arctan2(x[1], x[0]) / (2 * np.pi)      # in (-1/2, 1/2]
    if x[0] < 0 and x[1] < 0:                        # MINPACK's branch: (-1/4, 3/4]
        turn += 1
    return np.array([10 * (x[2] - 10 * turn), 10 * (np.hypot(x[0], x[1]) - 1), x[2]])


def watson(x):
    n = len(x)
    t = np.arange(1, 30)[:, None] / 29
    V = t ** np.arange(n)                            # powers t^j
    D = np.hstack([np.zeros((29, 1)), V[:, :-1] * np.arange(1, n)])
    s2 = V @ x
    r = D @ x - s2 ** 2 - 1
    f = (D - 2 * s2[:, None] * V).T @ r
    last = x[1] - x[0] ** 2 - 1
    f[0] += x[0] * (1 - 2 * last)
    f[1] += last
    return f


def chebyquad(x):
    n = len(x)
    f = np.array([np.polynomial.chebyshev.Chebyshev.basis(i)(2 * x - 1).mean() for i in range(1, n + 1)])
    for i in range(2, n + 1, 2):
        f[i - 1] += 1 / (i * i - 1)
    return f


def brown(x):
    f = x + x.sum() - (len(x) + 1)
    f[-1] = np.prod(x) - 1
    return f


def bvp(x):
    n = len(x)
    h = 1 / (n + 1)
    t = h * np.arange(1, n + 1)
    y = np.concatenate([[0], x, [0]])
    return 2 * x - y[:-2] - y[2:] + h * h * (x + t + 1) ** 3 / 2


def integral(x):
    n = len(x)
    h = 1 / (n + 1)
    t = h * np.arange(1, n + 1)
    G = np.minimum.outer(t, t) * (1 - np.maximum.outer(t, t))   # Green's function of -u''
    return x + h / 2 * G @ (x + t + 1) ** 3


def trigonometric(x):
    k = np.arange(1, len(x) + 1)
    return len(x) - np.cos(x).sum() + k * (1 - np.cos(x)) - np.sin(x)


def variably(x):
    k = np.arange(1, len(x) + 1)
    s = k @ (x - 1)
    return x - 1 + k * s * (1 + 2 * s * s)


def tridiagonal(x):
    y = np.concatenate([[0], x, [0]])
    return (3 - 2 * x) * x - y[:-2] - 2 * y[2:] + 1


def banded(x):
    n = len(x)
    g = x * (1 + x)
    return np.array([x[i] * (2 + 5 * x[i] ** 2) + 1 - g[max(0, i - 5):i + 2].sum() + g[i] for i in range(n)])


def nodes(n):
    return np.arange(1, n + 1) / (n + 1)


PROBLEMS = [
    ("Rosenbrock", rosenbrock, [-1.2, 1]), ("Powell singular", powell_singular, [3, -1, 0, 1]),
    ("Powell badly scaled", powell_bad, [0, 1]), ("Wood", wood, [-3, -1, -3, -1]),
    ("Helical valley", helical, [-1, 0, 0]), ("Watson 6", watson, np.zeros(6)),
    ("Watson 9", watson, np.zeros(9)), ("Chebyquad 5", chebyquad, nodes(5)),
    ("Chebyquad 6", chebyquad, nodes(6)), ("Chebyquad 7", chebyquad, nodes(7)),
    ("Chebyquad 9", chebyquad, nodes(9)), ("Brown 10", brown, np.full(10, 0.5)),
    ("Brown 30", brown, np.full(30, 0.5)), ("Brown 40", brown, np.full(40, 0.5)),
    ("BVP 10", bvp, nodes(10) * (nodes(10) - 1)), ("Integral 10", integral, nodes(10) * (nodes(10) - 1)),
    ("Trigonometric 10", trigonometric, np.full(10, 0.1)),
    ("Variably dim. 10", variably, 1 - np.arange(1, 11) / 10),
    ("Tridiagonal 10", tridiagonal, -np.ones(10)), ("Banded 10", banded, -np.ones(10)),
]


def jacobian(f, x):
    """Central differences with a step that keeps about 10 digits: enough for hybrj."""
    J = np.empty((len(x), len(x)))
    for j in range(len(x)):
        h = 6e-6 * max(1.0, abs(x[j]))
        e = np.zeros(len(x))
        e[j] = h
        J[:, j] = (f(x + e) - f(x - e)) / (2 * h)
    return J


def solve(f, x):
    r = root(f, x, jac=lambda y: jacobian(f, y), method="hybr", options={"xtol": 1e-14, "maxfev": 2000})
    return np.max(np.abs(f(r.x))) <= 1e-10, r


def main():
    np.seterr(all="ignore")
    if "--values" in sys.argv:
        for name, f, x0 in PROBLEMS:
            F = f(np.asarray(x0, float) + 0.1)
            print(f"{name:20s} sum f = {F.sum():.15e}   sum k f_k = {(np.arange(1, len(F) + 1) @ F):.15e}")
        return
    if "--starts" in sys.argv:
        with open(sys.argv[sys.argv.index("--starts") + 1]) as h:
            starts = [np.array(line.split(), float) for line in h]
        ok = [solve(PROBLEMS[k // 30][1], x)[0] for k, x in enumerate(starts)]
        print(f"MINPACK hybrj, random starting points: solved {sum(ok)} of {len(ok)}")
        return
    solved = 0
    runs = 0
    print("MINPACK hybrj (scipy.optimize.root, xtol 1e-14)")
    print(f"{'problem':20s} {'x0':>14s} {'10 x0':>14s} {'100 x0':>14s}")
    for name, f, x0 in PROBLEMS:
        cells = []
        for scale in (1, 10, 100):
            if scale > 1 and not np.any(x0):
                cells.append("-")
                continue
            x = np.asarray(x0, float) * scale
            ok, r = solve(f, x)
            runs += 1
            solved += ok
            cells.append(f"{'yes' if ok else 'NO'} {r.nfev}f {r.njev}J")
        print(f"{name:20s} " + " ".join(f"{c:>14s}" for c in cells))
    print(f"solved {solved} of {runs}")


if __name__ == "__main__":
    main()
