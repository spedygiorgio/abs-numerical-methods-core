"""Reference interior-point method for min c'x, A x = b, x >= 0, with PREC bits.

It is the predictor-corrector method of Mehrotra (SIAM J. Optim. 2, 1992), in the plain form of Wright, Primal-Dual
Interior-Point Methods (SIAM 1997), chapter 10.  It exists to take SNAPSHOTS of the Newton systems near the optimum.
Working with many digits, the iterates are those of the method and not of its rounding errors, and the systems are the
same on every machine.
"""
from flint import arb, arb_mat

from numerics import column, matrix, middle, pivots, select, to_arb


class Newton:
    """What is needed to write the Newton system at one iterate."""

    def __init__(self, mu, x, y, s):
        self.mu, self.x, self.y, self.s = mu, x, y, s


def solve(A, b, c, targets, log=None):
    """A: numpy array of doubles.  Returns (optimal value, [first iterate with mu <= t, for t in targets], rows, cols).

    rows and cols index a nonsingular submatrix of largest order: dependent rows, if any, are left out here (their
    multiplier is zero), and put back by who writes the systems.
    """
    rows, cols = pivots(A)
    m, n = len(rows), A.shape[1]
    sparse = [[(j, to_arb(A[i, j])) for j in range(n) if A[i, j]] for i in rows]
    by_column = [[] for _ in range(n)]
    for i, row in enumerate(sparse):
        for j, v in row:
            by_column[j].append((i, v))
    b = [to_arb(b[i]) for i in rows]
    c = [to_arb(v) for v in c]

    def times(x):
        return [sum((v * x[j] for j, v in row), arb(0)) for row in sparse]

    def transposed(y):
        return [sum((v * y[i] for i, v in col), arb(0)) for col in by_column]

    def inverse_normal(d):                                       # (A D A')^-1
        M = [[arb(0)] * m for _ in range(m)]
        for j, col in enumerate(by_column):
            for i, v in col:
                t = v * d[j]
                for k, w in col:
                    M[i][k] += t * w
        return middle(arb_mat(M).inv())

    def apply(M, v):
        return [r[0].mid() for r in (M * column(v)).tolist()]

    def dot(u, v):
        return sum((s * t for s, t in zip(u, v)), arb(0)).mid()

    # Starting point of Mehrotra.
    M = inverse_normal([arb(1)] * n)
    x = transposed(apply(M, b))
    y = apply(M, times(c))
    s = [ci - t for ci, t in zip(c, transposed(y))]
    zero = arb(0)
    dx, ds = max([-1.5 * v for v in x] + [zero]), max([-1.5 * v for v in s] + [zero])
    x, s = [v + dx for v in x], [v + ds for v in s]
    xs = dot(x, s)
    ex, es = xs / (2 * sum(s, zero)), xs / (2 * sum(x, zero))
    x, s = [(v + ex).mid() for v in x], [(v + es).mid() for v in s]

    found, targets = [], sorted(targets, reverse=True)
    for iteration in range(200):
        mu = dot(x, s) / n
        while len(found) < len(targets) and mu < targets[len(found)]:
            found.append(Newton(mu, list(x), list(y), list(s)))
        if mu < 1e-25:
            break
        rp = [bi - t for bi, t in zip(b, times(x))]
        rd = [ci - t - si for ci, t, si in zip(c, transposed(y), s)]
        d = [xi / si for xi, si in zip(x, s)]
        M = inverse_normal(d)

        def step(rc):                                            # S dx + X ds = rc
            rhs = [p + t for p, t in zip(rp, times([di * ri - ci / si for di, ri, ci, si in zip(d, rd, rc, s)]))]
            dy = apply(M, rhs)
            ds = [ri - t for ri, t in zip(rd, transposed(dy))]
            return [ci / si - di * t for ci, si, di, t in zip(rc, s, d, ds)], dy, ds

        def longest(v, dv):
            return min([-t / u for t, u in zip(v, dv) if u < 0] + [arb(1000)])

        dx, dy, ds = step([-xi * si for xi, si in zip(x, s)])
        ap, ad = min(longest(x, dx), arb(1)), min(longest(s, ds), arb(1))
        affine = dot([u + ap * v for u, v in zip(x, dx)], [u + ad * v for u, v in zip(s, ds)]) / n
        sigma = (affine / mu) ** 3
        dx, dy, ds = step([sigma * mu - xi * si - u * v for xi, si, u, v in zip(x, s, dx, ds)])
        ap, ad = min(longest(x, dx) * 0.99, arb(1)), min(longest(s, ds) * 0.99, arb(1))
        x = [(u + ap * v).mid() for u, v in zip(x, dx)]
        y = [(u + ad * v).mid() for u, v in zip(y, dy)]
        s = [(u + ad * v).mid() for u, v in zip(s, ds)]
        if log:
            log(iteration, float(mu))
    return float(dot(c, x)), found, rows, cols


def newton_systems(A, b, c, it, rows, cols):
    """The two systems of the affine step at the iterate `it`, for ALL the rows of A, with PREC bits.

    Returns {name: (matrix, right-hand side, solution, pivot rows, pivot columns)}.  With D^2 = X S^-1,
        normal      A D^2 A' dy = rp + A D^2 (rd + s)
        augmented   [-D^-2  A'; A  0] [dx; dy] = [rd + s; rp]
    When A has dependent rows dy is not unique: the one of minimum norm is given.
    """
    m, n = A.shape
    F, x = matrix(A), column(it.x)
    Ft = F.transpose()
    y = [arb(0)] * m
    for k, i in enumerate(rows):
        y[i] = it.y[k]
    # The dependent rows of these problems are consistent, so rp vanishes on them as it does on the others.
    rp = column(b) - F * x
    rds = column(c) - Ft * column(y)                             # rd + s
    d2 = [xi / si for xi, si in zip(it.x, it.s)]
    FD = arb_mat([[v * d for v, d in zip(row, d2)] for row in F.tolist()])
    N = FD * Ft
    r1 = rp + FD * rds
    # Unique part: solve on the independent rows, then project on the range of A.
    part = select(N, rows, rows).inv() * select(r1, rows, [0])
    if len(rows) < m:
        full = [[arb(0)] for _ in range(m)]
        for k, i in enumerate(rows):
            full[i] = [part[k, 0]]
        J = select(F, range(m), cols)
        dy = J * ((J.transpose() * J).inv() * (J.transpose() * arb_mat(full)))
    else:
        dy = part
    back = (Ft * dy).tolist()
    dx = [d * (back[j][0] - rds[j, 0]) for j, d in enumerate(d2)]
    K = [[arb(0)] * (n + m) for _ in range(n + m)]
    f = F.tolist()
    for j in range(n):
        K[j][j] = -1 / d2[j]
        for i in range(m):
            K[j][n + i] = K[n + i][j] = f[i][j]
    stack = rds.tolist() + rp.tolist()
    solution = [[v] for v in dx] + dy.tolist()
    index = list(range(n)) + [n + i for i in rows]
    return {"normal": (N, r1, dy, rows, rows),
            "augmented": (arb_mat(K), arb_mat(stack), arb_mat(solution), index, index)}
