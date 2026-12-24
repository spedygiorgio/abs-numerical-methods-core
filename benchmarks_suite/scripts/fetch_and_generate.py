#!/usr/bin/env python3
"""Download the public data, generate the analytic problems, check everything and write manifest.json.

    pip install -r benchmarks_suite/requirements.txt
    python benchmarks_suite/scripts/fetch_and_generate.py            # about 3 minutes on 4 cores
    python benchmarks_suite/scripts/fetch_and_generate.py --only c1  # only the problems whose task name contains "c1"
    python benchmarks_suite/scripts/validate.py                      # independent check of the files

The script can be run again at will: the downloads are kept in data/raw, and the files it writes are identical, bit by
bit, on every machine (see numerics.py for how).  At the end it compares the checksums with those of the manifest
found at the start, and says if anything changed.  A run with --only does not touch the manifest.

Layout: benchmarks_suite/data/<id>/A.mtx, b.vec, x_exact.vec and, for some problems, other files listed in "files".
"""
import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import comb
from pathlib import Path

import numpy as np
from flint import arb, arb_mat, fmpq

import interior_point
from numerics import (PREC, UNIT, Random, Reference, column, matrix, pivots, select, sha256, significant,
                      solve_integer, to_arb, to_numpy, write_matrix, write_vector)
from sources import FILES, Sources

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"

# Names of the methods to try, used in "recommended_abs_variants".  README.md says which function of ABSPACK is which.
MH, MHR = "modified_huang", "modified_huang_reprojection"
LU, LX, INC = "implicit_lu", "implicit_lx", "implicit_lx_incremental"
LS, IABS = "abs_least_squares", "iabs_diophantine"

BOSP = ("Bodon E., Del Popolo A., Luksan L., Spedicato E., Computational experiments with ABS algorithms for "
        "overdetermined linear systems, arXiv:math/0105075 (2001)")
HANSEN = "Hansen P.C., Regularization Tools: a Matlab package, Numer. Algorithms 6 (1994) 1-35"
HANSEN_URL = "https://www.imm.dtu.dk/~pcha/Regutools/"
HIGHAM = "Higham N.J., Accuracy and Stability of Numerical Algorithms, 2nd ed., SIAM 2002, chapter 28"


# ==== one instance: files and entry of the manifest ====================================================================

def norm(v):
    return float(sum((t * t for t in v), arb(0)).sqrt())


def instance(id, domain, citation, url, A, b, why, variants, *, x=None, truth=None, detail="", exact=None, rank=None,
             index=None, kind=None, cond=None, consistent=True, spd=False, extra=(), info=None, certified=False):
    """Write the files of a problem and return its entry of the manifest.

    A, b      numpy arrays, exactly as they are written: doubles or Python integers
    x         reference solution with PREC bits.  None: computed here, least squares of minimum norm
    exact     the matrix before rounding to double, if it differs.  Needed when rounding raises the rank, and to
              give the condition number before rounding (cond_2_before_rounding)
    rank      theoretical rank, if rounding the entries changes it (then exact and index are needed, or cond and x)
    index     (rows, columns) of a nonsingular submatrix of `exact` of largest order
    consistent  whether A x = b has solutions (up to rounding): if not, x solves the least-squares problem
    extra     other files: (name, "matrix" or "vector" or "json", content)
    certified   x has 15 digits, not 17: the tolerance of the checks is larger
    """
    m, n = A.shape
    floats = A.astype(float)
    integer = A.dtype == object
    stored = matrix(A)
    rhs = column(b)
    rows, cols = pivots(A)
    stored_rank = len(rows)
    rank = stored_rank if rank is None else rank
    singular = np.linalg.svd(floats, compute_uv=False)
    in_doubles = singular[0] / singular[rank - 1] if singular[rank - 1] > 0 else np.inf

    # Reference with many digits.  If rounding has raised the rank, the pseudoinverse of the rounded matrix means
    # nothing: the one of the matrix before rounding is used.
    ref = ref_exact = before = None
    if stored_rank == rank and min(m, n) <= 400:
        ref = Reference(stored, rows, cols)
    if exact is not None and (stored_rank != rank or in_doubles > 1e10):
        ref_exact = Reference(exact, *index)
        before = significant(float(np.linalg.norm(to_numpy(exact), 2)) * ref_exact.norm(), 3)
    if cond is None:
        # Beyond 1e10 the smallest singular value computed in doubles has few correct digits, or none.
        cond = in_doubles if in_doubles < 1e10 else singular[0] * (ref or ref_exact).norm()
    if x is None:
        x = [r[0] for r in (ref or ref_exact).solve(rhs).tolist()]
        truth = truth or "svd_f64_reference"
        by_svd = np.linalg.lstsq(floats, np.array(b, float), rcond=singular[rank - 1] / singular[0] / 2)[0]
        gap = float(np.max(np.abs(by_svd - np.array([float(t) for t in x])))) / max(abs(float(t)) for t in x)
        detail = (detail + f"  Computed with {PREC} bits and rounded; numpy's SVD solution in doubles agrees "
                           f"to about {gap:.0e} (relative).").strip()
    x = [to_arb(t) for t in x]
    xf = [float(t) for t in x]
    size = max(abs(t) for t in xf) or 1.0

    # An integer solution is one among many: the difference from the solution of minimum norm would mean nothing.
    if truth == "integer_exact":
        ref = None

    # Error that nobody can avoid: the files hold rounded numbers, so their exact solution is not exactly x.
    floor = None
    if ref is not None:
        moved = [abs(float(s[0] - t)) for s, t in zip(ref.solve(rhs).tolist(), x)]
        floor = max(moved) / size

    residual = norm([r[0] for r in (stored * column(xf) - rhs).tolist()])
    scale = float(np.linalg.norm(floats)) * norm(map(to_arb, xf)) + norm(map(to_arb, b))
    slack = (400 if certified else 4) * UNIT * scale                     # 4 units of rounding, or 15 digits

    folder = DATA / id
    folder.mkdir(parents=True, exist_ok=True)
    files, sums = {}, {}

    def put(key, name, form, content):
        path = folder / name
        if form == "matrix":
            write_matrix(path, content, f"{id}, {name}: see benchmarks_suite/manifest.json")
        elif form == "vector":
            write_vector(path, content)
        else:
            path.write_text(json.dumps(content, indent=1) + "\n")
        files[key] = f"data/{id}/{name}"
        sums[key] = sha256(path)

    put("A", "A.mtx", "matrix", A)
    put("b", "b.vec", "vector", b)
    put("x_exact", "x_exact.vec", "vector", [int(v) for v in xf] if integer and all(
        v == int(v) and abs(v) < 2 ** 53 for v in xf) and truth in ("integer_exact", "exact_analytic") else xf)
    for name, form, content in extra:
        put(name.split(".")[0], name, form, content)

    if kind is None:
        kind = ("rank_deficient" if rank < min(m, n) else "square" if m == n else
                "overdetermined" if m > n else "underdetermined")
    baselines = ["lapack_svd", "lapack_qr_pivoting"] + (["lapack_lu"] if m == n == rank else []) + (
        ["lapack_qr"] if rank == min(m, n) and m != n else []) + (["lapack_cholesky"] if spd else [])
    eps = np.finfo(float).eps
    return {
        "id": id, "category": int(id[1]), "domain": domain, "source_citation": citation, "url": url,
        "problem_type": kind, "rows": m, "cols": n, "true_rank": rank, "cond_2_approx": significant(cond, 3),
        **({"cond_2_before_rounding": before} if before else {}),
        "density": significant(np.count_nonzero(floats) / (m * n), 4), "nonzeros": int(np.count_nonzero(floats)),
        "recommended_abs_variants": variants, "baselines": baselines,
        "ground_truth_type": truth, "ground_truth_detail": detail,
        "files": files, "sha256": sums, "relevance": why,
        "rank_of_stored_matrix": stored_rank,
        "rank_estimated_by_svd_f64": int(np.sum(singular > max(m, n) * eps * singular[0])),
        "consistent": bool(consistent),
        "x_error_from_rounded_data": significant(floor, 2) if floor is None or floor > 1e-17 else 0.0,
        "residual_2_of_x_exact": 0.0 if consistent else significant(residual, 12),
        "residual_tolerance": significant(slack, 3),
        **({"details": info} if info else {}),
    }, residual <= slack if consistent else True


def rounded(M):
    return to_numpy(M)


def dot_rhs(M, x):
    """A x* computed with PREC bits and rounded once: the best right-hand side for a known solution."""
    return np.array([float(r[0]) for r in (M * column(x)).tolist()])


def integers(rows):
    return np.array([[int(v) for v in r] for r in rows], dtype=object)


def name_of(v):
    return f"{v:.0e}".replace("e-0", "e-").replace("e+0", "e").replace("e+", "e")


# ==== category 1: classical matrices ==================================================================================

def lauchli(S):
    citation = ("Lauchli P., Jordan-Elimination und Ausgleichung nach kleinsten Quadraten, Numer. Math. 3 (1961) "
                "226-240; test matrix in " + HIGHAM)
    for n in (10, 100):
        for k in (4, 6, 8, 10):
            e = Fraction(1, 10 ** k)
            M = matrix([[1] * n] + [[e if i == j else 0 for j in range(n)] for i in range(n)])
            info = {"n": n, "epsilon": float(e)}
            why = (f"A'A = ee' + eps^2 I: eps^2 = {float(e * e):.0e} "
                   + ("is lost in the sum, so A'A is singular in doubles" if k >= 8 else "still survives in A'A")
                   + "; shows the cost of forming normal equations")
            A = rounded(M)
            yield instance(f"c1_lauchli_over_n{n}_eps1e-{k}", "Classical test matrices", citation,
                           "https://doi.org/10.1007/BF01386022", A, dot_rhs(M, [1] * n), why, [LS, MH, MHR, LX],
                           x=[1] * n, truth="exact_analytic", detail="x* = (1, ..., 1)", info=info)
            # Transposed: the solution of minimum norm is A'w; with w = (1, ..., 1) it is (n, eps, ..., eps).
            T = M.transpose()
            x = [n] + [e] * n
            yield instance(f"c1_lauchli_under_n{n}_eps1e-{k}", "Classical test matrices", citation,
                           "https://doi.org/10.1007/BF01386022", rounded(T), dot_rhs(T, x),
                           why.replace("A'A", "AA'") + "; minimum-norm solution", [MH, MHR, LX],
                           x=x, truth="exact_analytic", detail="x* = A'(1, ..., 1), the solution of minimum norm",
                           info=info)


def pei(S):
    for n in (20, 50, 100):
        for k in (2, 6, 10, 12):
            a = Fraction(1, 10 ** k)
            M = matrix([[1 + a if i == j else 1 for j in range(n)] for i in range(n)])
            yield instance(f"c1_pei_n{n}_alpha1e-{k}", "Classical test matrices",
                           "Pei M.L., A test matrix for inversion procedures, Comm. ACM 5 (1962) 508",
                           "https://doi.org/10.1145/368959.368975", rounded(M), dot_rhs(M, [1] * n),
                           "alpha I + ee': n - 1 equal small eigenvalues, so all the rows after the first are nearly "
                           "dependent.  The entry 1 + alpha is rounded: x_error_from_rounded_data says how much that "
                           "costs", [LX, LU, MH, MHR], x=[1] * n, truth="exact_analytic", detail="x* = (1, ..., 1)",
                           exact=M, index=(range(n), range(n)), spd=True, info={"n": n, "alpha": float(a)})


def hilbert_pascal(S):
    for n in (6, 8, 10, 12, 15):
        M = matrix([[Fraction(1, i + j + 1) for j in range(n)] for i in range(n)])
        full = range(n), range(n)
        yield instance(f"c1_hilbert_n{n}", "Classical test matrices",
                       "Hilbert D., Acta Math. 18 (1894) 155-159; test matrix in " + HIGHAM,
                       "https://doi.org/10.1007/BF02418278", rounded(M), dot_rhs(M, [1] * n),
                       "Singular values that decrease geometrically down to and below the rounding unit: separates "
                       "the methods that keep a small residual from those that do not", [MHR, MH, LX, LU],
                       x=[1] * n, truth="exact_analytic", detail="x* = (1, ..., 1)", spd=True, exact=M, index=full,
                       info={"n": n})
    for n in (6, 8, 10, 12):
        A = integers([[comb(i + j, i) for j in range(n)] for i in range(n)])
        b = [sum(row) for row in A.tolist()]
        yield instance(f"c1_pascal_n{n}", "Classical test matrices",
                       "Pascal matrix P_ij = C(i+j, i), determinant 1; test matrix in " + HIGHAM,
                       "https://doi.org/10.1137/1.9780898718027.ch28", A, b,
                       "Integer, unimodular and ill conditioned: no rounding in the data, so every error is due to "
                       "the method; the integer ABS method solves it exactly", [LX, LU, MH, MHR, IABS],
                       x=[1] * n, truth="exact_analytic", detail="x* = (1, ..., 1), exact in the files too",
                       spd=True, info={"n": n})


def kahan(S):
    theta = arb(fmpq(6, 5))
    s, c = theta.sin(), theta.cos()
    for n in (30, 60, 90):
        M = arb_mat([[s ** i * (1 if i == j else -c if j > i else 0) for j in range(n)] for i in range(n)])
        yield instance(f"c1_kahan_n{n}", "Classical test matrices",
                       "Kahan W., Numerical linear algebra, Canad. Math. Bull. 9 (1966) 757-801; test matrix in " + HIGHAM,
                       "https://doi.org/10.4153/CMB-1966-083-2", rounded(M), dot_rhs(M, [1] * n),
                       "QR with column pivoting makes no exchange and does not see how small the last singular value "
                       "is: a hard test for the decision on the rank.  theta = 1.2, no perturbation of the diagonal",
                       [LX, MH, MHR, LU], x=[1] * n, truth="exact_analytic", detail="x* = (1, ..., 1)",
                       exact=M, index=(range(n), range(n)), info={"n": n, "theta": 1.2})


def bergamo(S):
    """The deterministic problems IDF1, IDF2, IDF3 and the random ones IR500R, IR500C of the Bergamo experiments."""
    url = "https://arxiv.org/abs/math/0105075"
    for n in (10, 50, 200, 1000):
        A = integers([[abs(i - j) for j in range(n)] for i in range(n)])
        x = [Fraction(n, n - 1)] + [0] * (n - 2) + [Fraction(1, n - 1)]
        yield instance(f"c1_micchelli_fiedler_n{n}", "ABS literature",
                       "Li Z., Liu S., Del Popolo A., arXiv:math/0105167 (2001), which solves n = 1000 with b_k = k; "
                       "problem IDF1 of " + BOSP, "https://arxiv.org/abs/math/0105167", A, list(range(1, n + 1)),
                       "a_ij = |i - j|, the matrix of the published test of the implicit LU method in C++; zero "
                       "diagonal, so pivoting is needed", [LU, LX, MH, MHR], x=x, truth="exact_analytic",
                       detail="x* = (n, 0, ..., 0, 1)/(n - 1), found with second differences", info={"n": n})
    for m, n in ((100, 100), (200, 40), (40, 200)):
        A = integers([[(i - j) ** 2 for j in range(n)] for i in range(m)])
        yield instance(f"c1_idf2_{m}x{n}", "ABS literature", "Problem IDF2 of " + BOSP, url, A,
                       [sum(r) for r in A.tolist()],
                       "a_ij = |i - j|^2, exact rank 3: Huang without reprojection finds full rank in the paper",
                       [MH, MHR, LX, LS], info={"size": [m, n]}, detail="b = A (1, ..., 1).")
    for m, n in ((105, 95), (95, 105)):
        # i, j from 1, and m + n is even, so the entries are integers.
        A = integers([[i + j - (m + n) // 2 for j in range(1, n + 1)] for i in range(1, m + 1)])
        yield instance(f"c1_idf3_{m}x{n}", "ABS literature", "Problem IDF3 of " + BOSP, url, A,
                       [sum(r) for r in A.tolist()],
                       "a_ij = i + j - (m + n)/2, exact rank 2.  The paper prints an absolute value, but its tables "
                       "report rank 2, which holds only without it", [MH, MHR, LX, LS], info={"size": [m, n]},
                       detail="b = A (1, ..., 1).")
    for letter, k in (("r", 20), ("r", 40), ("c", 20), ("c", 40)):
        n, seed = 100, 500 + k
        g = Random(seed)
        A = np.array([[float(g.integer(-500, 500)) for _ in range(n)] for _ in range(n)])
        A[2] = A[1]                              # rows 2 and 3 equal, except in column 5: 0 and 2^-k
        A[1, 4], A[2, 4] = 0.0, 2.0 ** -k
        A = A if letter == "r" else A.T.copy()
        x = [g.integer(-10, 10) for _ in range(n)]
        what = "rows" if letter == "r" else "columns"
        yield instance(f"c1_ir500{letter}_n{n}_pow2-{k}", "ABS literature", f"Problem IR500{letter.upper()} of " + BOSP,
                       url, A, dot_rhs(matrix(A), x),
                       f"Two {what} equal except for 2^-{k} in one entry: one small singular value, all the others "
                       "large", [LX, LU, MH, MHR], x=x, truth="exact_analytic",
                       detail="x* random integers in [-10, 10]", info={"n": n, "seed": seed, "exponent": k})


def synthetic_rank(S):
    """A = U Sigma V' with U and V random orthonormal columns and geometric singular values from 1 to 1/kappa."""
    for m, n, r in ((60, 40, 25), (40, 60, 25), (100, 100, 60), (200, 120, 80)):
        for k in (2, 6, 10):
            seed = 1000 * m + n + k
            g = Random(seed)

            def orthonormal(rows):               # Gram-Schmidt on Gaussian columns: uniform on the orthonormal ones
                columns = []
                for _ in range(r):
                    v = [g.normal() for _ in range(rows)]
                    for q in columns:
                        t = sum((a * b for a, b in zip(q, v)), arb(0))
                        v = [b - t * a for a, b in zip(q, v)]
                    size = sum((t * t for t in v), arb(0)).sqrt()
                    columns.append([t / size for t in v])
                return arb_mat(columns).transpose()

            U, V = orthonormal(m), orthonormal(n)
            sigma = [(arb(10) ** arb(fmpq(-k * i, r - 1))) for i in range(r)]
            US = arb_mat([[v * t for v, t in zip(row, sigma)] for row in U.tolist()])
            M = US * V.transpose()
            x = [row[0] for row in (V * arb_mat([[g.normal()] for _ in range(r)])).tolist()]
            yield instance(f"c1_svd_{m}x{n}_r{r}_kappa1e{k}", "Synthetic matrices of incomplete rank",
                           "Definition in the script: A = U Sigma V', Haar factors, sigma_i = kappa^(-(i-1)/(r-1))",
                           "benchmarks_suite/scripts/fetch_and_generate.py", rounded(M), dot_rhs(M, x),
                           "Known rank and known gap: the discarded singular values are at the rounding level, the "
                           f"smallest true one is 1e-{k}" + (", hard to tell apart" if k == 10 else ""),
                           [MH, MHR, LX, LS], x=x, rank=r, cond=10.0 ** k, truth="exact_analytic",
                           detail="x* = V z: it is in the row space, so it is the solution of minimum norm",
                           info={"seed": seed, "rank": r, "kappa": 10.0 ** k})


# ==== category 2: regression ==========================================================================================

def nist(S):
    for name in ["Longley", "Filip"] + [f"Wampler{i}" for i in range(1, 6)]:
        y, data, beta, sd, rss = S.nist(name)
        if name == "Longley":
            rows = [[Fraction(1)] + r for r in data]
        else:                                    # polynomials: the powers are exact, then rounded once
            rows = [[r[0] ** j for j in range(len(beta))] for r in data]
        A = np.array([[float(v) for v in r] for r in rows])
        b = np.array([float(v) for v in y])
        # The certified estimates must be those of the least-squares problem, solved here with many digits.
        M = matrix(rows)
        mine = [float(r[0]) for r in Reference(M, *pivots(rows)).solve(column(y)).tolist()]
        worst = max(abs(u - float(v)) / abs(float(v)) for u, v in zip(mine, beta))
        assert worst < 1e-13, (name, worst)
        reference = {"Longley": "Longley J.W., J. Amer. Statist. Assoc. 62 (1967) 819-841",
                     "Filip": "Filippelli A., NIST"}.get(name, "Wampler R.H., J. Amer. Statist. Assoc. 65 (1970) 549-565")
        yield instance(
            f"c2_nist_{name.lower()}", "Regression", f"NIST Statistical Reference Datasets, {name}.dat; {reference}",
            f"https://www.itl.nist.gov/div898/strd/lls/data/{name}.shtml", A, b,
            {"Longley": "Macroeconomic data, strongly collinear: the historical test of regression programs",
             "Filip": "Polynomial of degree 10: many programs refuse it or lose all the digits.  NumPy's default "
                      "tolerance finds rank 10"}.get(
                name, "Polynomial of degree 5 on 0..20; from 3 to 5 only the size of the residuals grows, which "
                      "shows the term with the square of the condition number"),
            [LS, MH, MHR], x=[to_arb(v) for v in beta], truth="nist_certified", certified=True,
            consistent=name in ("Wampler1", "Wampler2"),
            detail=f"Certified estimates (15 digits); our own solution with {PREC} bits agrees within {worst:.0e}",
            extra=[("certified.json", "json", {
                "estimates": [float(v) for v in beta], "standard_deviations": [float(v) for v in sd],
                "residual_sum_of_squares": float(rss), "degrees_of_freedom": len(y) - len(beta)})])


def harwell_boeing(S):
    for name in ("well1033", "illc1033"):
        A, b = S.matrix_market(f"{name}.mtx.gz"), S.matrix_market(f"{name}_rhs1.mtx.gz").ravel()
        citation = ("Harwell-Boeing collection, set LSQ: Duff I.S., Grimes R.G., Lewis J.G., ACM Trans. Math. Softw. "
                    "15 (1989) 1-14; from Paige C.C., Saunders M.A., LSQR, ibid. 8 (1982) 43-71")
        url = f"https://math.nist.gov/MatrixMarket/data/Harwell-Boeing/lsq/{name}.html"
        why = ("Gravity-meter survey" + (", worse conditioned than well1033" if name == "illc1033" else "")
               + "; sparse and overdetermined, the classical real test of least-squares programs")
        yield instance(f"c2_{name}", "Regression", citation, url, A, b, why, [LS, MH, MHR], consistent=False,
                       detail="Least-squares solution with the right-hand side of the collection.")
        # Quick test.  The first columns would be useless (they are orthogonal); the first rows are rank deficient.
        cols = [j for j in range(A.shape[1]) if A[:200, j].any()]
        yield instance(f"c2_{name}_slice200", "Regression", citation, url, A[np.ix_(range(200), cols)], b[:200],
                       "Part of " + name + " for quick runs: the first 200 rows and the columns that they touch.  Real "
                       "data of incomplete rank, with rows and columns in excess",
                       [LS, MH, MHR], consistent=False, detail="Least-squares solution of minimum norm.",
                       info={"rows_from_0": [0, 199], "columns_from_0": cols})


# ==== category 3: linear programming and portfolios ====================================================================

def netlib(S, name):
    mps, A, b, c, optimum = S.linear_program(name)
    (DATA / "mps").mkdir(parents=True, exist_ok=True)
    (DATA / "mps" / f"{name}.mps").write_text(mps, newline="\n")
    info = {"published_optimum": optimum, "mps": f"data/mps/{name}.mps"}
    value, snapshots, rows, cols = interior_point.solve(A, b, c, [1e-4, 1e-8])
    assert abs(value - optimum) < 1e-6 * abs(optimum), (name, value, optimum)
    info["optimum_found"] = significant(value, 11)
    for target, it in zip(("1e-4", "1e-8"), snapshots):
        for form, (M, r, x, I, J) in interior_point.newton_systems(A, b, c, it, rows, cols).items():
            deficient = len(rows) < A.shape[0]
            yield instance(
                f"c3_{name}_{form}_mu{target}", "Interior-point methods",
                f"Netlib LP collection, problem {name.upper()}: Gay D.M., COAL Newsletter 13 (1985) 10-12",
                f"https://www.netlib.org/lp/data/{name}",
                rounded(M), np.array([float(v[0]) for v in r.tolist()]),
                ("Normal equations A D^2 A' dy = r" if form == "normal" else "Augmented system in (dx, dy)")
                + " of the affine step near the optimum: D^2 = X S^-1 ranges over many orders of magnitude"
                + (f"; {A.shape[0] - len(rows)} equations of the problem are dependent" if deficient else ""),
                [LX, LU, MH, MHR], x=[v[0] for v in x.tolist()], exact=M, rank=len(I), index=(I, J),
                truth="svd_f64_reference", spd=form == "normal" and not deficient,
                detail=f"Newton direction computed with {PREC} bits from the unrounded iterate, then rounded"
                       + ("; minimum norm in dy" if deficient else "")
                       + ".  Doubles are not enough here, so it is not an SVD solution.",
                info={**info, "mu": significant(float(it.mu), 6), "problem_size": list(A.shape),
                      "rank_of_constraints": len(rows)})


def markowitz(S, which, window):
    """Minimum-variance portfolio, to which linear constraints are added one at a time."""
    title, file = {"eurostoxx": ("EuroStoxx50", "EURO STOXX 50"), "ftse": ("FTSE100", "FTSE 100")}[which]
    prices = S.r_object("FRAPO.tar.gz", f"data/{title}.rda", title)
    names = [str(t) for t in prices.columns]
    P = prices.to_numpy().astype(float)[-window - 1:]
    n = len(names)
    logs = [[to_arb(v).log() for v in row] for row in P]
    R = [[v - u for u, v in zip(s, t)] for s, t in zip(logs, logs[1:])]
    mean = [sum(col, arb(0)) / window for col in zip(*R)]
    X = arb_mat([[v - u for u, v in zip(mean, row)] for row in R])
    Q = rounded(X.transpose() * X * (arb(1) / (window - 1)))             # sample covariance of the weekly returns
    mu = [float(v) for v in mean]

    C, d, labels = [[1.0] * n], [1.0], ["budget: the weights sum to 1"]
    C.append(mu)
    d.append(float(sum(mean, arb(0)) / n))
    labels.append("expected return equal to the average of the shares")
    if which == "eurostoxx":
        markets = sorted({t.split(".")[-1] for t in names})
        left = Fraction(1)
        for k, market in enumerate(markets):
            member = [t.split(".")[-1] == market for t in names]
            # Multiples of 1/1024 are exact in doubles, so the last constraint is exactly dependent on the others.
            share = left if k == len(markets) - 1 else Fraction(round(1024 * Fraction(sum(member), n)), 1024)
            left -= share
            C.append([float(v) for v in member])
            d.append(float(share))
            labels.append(f"weight of the shares quoted in .{market}"
                          + (" (depends on the previous ones)" if k == len(markets) - 1 else ""))
    inverse = matrix(Q).inv()

    def solve(C, d):
        """Weights and multipliers, exactly: min w'Qw/2 with C w = d.  Dependent rows get the multipliers of least norm."""
        B, h = matrix(C), column(d)
        I, J = pivots(np.array(C))
        BI = select(B, I, range(n))
        half = inverse * BI.transpose()
        w = half * ((BI * half).inv() * select(h, I, [0]))
        # Q w + C'l = 0
        g = matrix(Q) * w
        l = Reference(B.transpose(), J, I).solve(g)
        return [t[0] for t in w.tolist()], [-t[0] for t in l.tolist()]

    steps = [solve(C[:k + 1], d[:k + 1])[0] for k in range(len(C))]
    # Then, as an active-set method does, the most negative weight is fixed to zero, until none is left.
    while len(C) < n - 1:
        worst = min(range(n), key=lambda j: float(steps[-1][j]))
        if float(steps[-1][worst]) > -1e-12:
            break
        C.append([float(j == worst) for j in range(n)])
        d.append(0.0)
        labels.append(f"no {names[worst]}")
        steps.append(solve(C, d)[0])
    k = len(C)
    w, l = solve(C, d)
    Cn = np.array(C)
    K = np.block([[Q, Cn.T], [Cn, np.zeros((k, k))]])
    correlation = Q / np.sqrt(np.outer(np.diag(Q), np.diag(Q)))
    yield instance(
        f"c3_markowitz_{which}_w{window}", "Portfolio selection",
        f"Weekly prices of {n} shares of the {file}, 2003-2008: Cesarone F., Scozzari A., Tardella F., Portfolio "
        "selection problems in practice, arXiv:1105.3594; from the CRAN package FRAPO 0.4-2",
        "https://cran.r-project.org/package=FRAPO", K, np.array([0.0] * n + d),
        "Constraints arrive one at a time: update the solution (cost n^2) or factorize again (cost n^3)?  "
        "A.mtx is the last system; Q, C, d and x_steps hold the whole sequence"
        + ("; one constraint is redundant" if which == "eurostoxx" else ""),
        [INC, LX, MH, MHR], x=w + l, truth="svd_f64_reference", kind="incremental",
        detail=f"Computed with {PREC} bits and rounded; column k of x_steps holds the weights after k constraints.",
        extra=[("Q.mtx", "matrix", Q), ("C.mtx", "matrix", Cn), ("d.vec", "vector", d),
               ("x_steps.mtx", "matrix", np.array([[float(v) for v in s] for s in steps]).T),
               ("constraints.json", "json", labels)],
        info={"shares": n, "constraints": k, "weekly_returns": window,
              "cond_2_covariance": significant(np.linalg.cond(Q), 3),
              "average_correlation": significant(correlation[np.triu_indices(n, 1)].mean(), 3)})


# ==== category 4: actuarial problems ==================================================================================

def claims(S):
    """Age-period-cohort model on the Taylor-Ashe triangle: log of the incremental claims, all the indicator columns."""
    T = np.array(S.r_object("ChainLadder.tar.gz", "data/GenIns.RData", "GenIns"))
    cells = [(i, j) for i in range(10) for j in range(10) if i + j < 10]
    paid = [int(T[i, j] - (T[i, j - 1] if j else 0)) for i, j in cells]
    assert min(paid) > 0 and paid[0] == 357848
    y = np.array([float(to_arb(v).log()) for v in paid])
    citation = ("Taylor G.C., Ashe F.R., Second moments of estimates of outstanding claims, J. Econometrics 23 (1983) "
                "37-61; Mack T., ASTIN Bull. 23 (1993) 213-225, table 1; from the CRAN package ChainLadder 0.2.21")
    url = "https://cran.r-project.org/package=ChainLadder"
    for form in ("full", "corner"):
        # origin year i (cohort), development year j (age), calendar year i + j (period)
        first = 0 if form == "full" else 1       # corner: the first level of each factor is left out
        X = integers([[1] + [int(v == k) for v in (i, j, i + j) for k in range(first, 10)] for i, j in cells])
        yield instance(f"c4_apc_taylor_ashe_{form}", "Claims reserving", citation, url, X, y,
                       "Age-period-cohort model: "
                       + ("4 dependent columns, 3 from the indicators and " if form == "full" else "")
                       + "1 from period = age + cohort, which no constraint on the levels removes.  Integer matrix, "
                       "so the rank is exact", [MH, MHR, LS, LX], consistent=False,
                       detail="Least-squares solution of minimum norm.",
                       extra=[("claims.vec", "vector", paid)],
                       info={"rows": "cells of the triangle, by origin year", "columns":
                             "intercept, origin, development, calendar"})
        assert len(pivots(X)[0]) == 27


def graduation(S):
    """Whittaker-Henderson: min sum w (z - y)^2 + lambda sum (third differences of z)^2."""
    table = S.r_object("StMoMo.tar.gz", "data/EWMaleData.rda", "EWMaleData")
    k = int(np.flatnonzero(np.asarray(table["years"]) == 2011)[0])
    deaths, exposure = (np.asarray(table[t])[:, k].astype(float) for t in ("Dxt", "Ext"))
    n = len(deaths)
    assert n == 101 and exposure.min() > 0
    W = [to_arb(v) for v in exposure]
    y = [to_arb(u) / to_arb(v) for u, v in zip(deaths, exposure)]
    D = matrix([[{0: -1, 1: 3, 2: -3, 3: 1}.get(j - i, 0) for j in range(n)] for i in range(n - 3)])
    DD = (D.transpose() * D).tolist()
    for e in (2, 6, 10):
        lam = arb(10) ** e
        N = arb_mat([[lam * DD[i][j] + (W[i] if i == j else 0) for j in range(n)] for i in range(n)])
        r = arb_mat([[w * v] for w, v in zip(W, y)])
        z = [t[0] for t in (N.inv() * r).tolist()]
        root = [w.sqrt() for w in W]
        B = arb_mat([[root[i] if i == j else 0 for j in range(n)] for i in range(n)]
                    + [[lam.sqrt() * t for t in row] for row in D.tolist()])
        tall = arb_mat([[q * v] for q, v in zip(root, y)] + [[arb(0)]] * (n - 3))
        for form, M, h in (("normal", N, r), ("lsq", B, tall)):
            yield instance(
                f"c4_whittaker_{form}_lambda1e{e}", "Graduation of mortality rates",
                "Whittaker E.T., Proc. Edinburgh Math. Soc. 41 (1923) 63-75; Henderson R., Trans. Actuar. Soc. Amer. "
                "25 (1924) 29-40.  Data: Human Mortality Database, England and Wales, males, 2011, ages 0-100, from "
                "the CRAN package StMoMo 0.4.1", "https://www.mortality.org", rounded(M),
                np.array([float(t[0]) for t in h.tolist()]),
                f"Weights = exposures, from {exposure.min():.0f} to {exposure.max():.0f} lives; "
                + ("normal form: the condition number is the square of the other form's" if form == "normal" else
                   "rectangular form (W^1/2; lambda^1/2 D): what a least-squares method should be given"),
                [LX, LU, MH, MHR] if form == "normal" else [LS, MH, MHR], x=z, exact=M,
                index=(range(n), range(n)),
                truth="svd_f64_reference", spd=form == "normal", consistent=form == "normal",
                detail=f"Computed with {PREC} bits from the unrounded data and rounded; the same for both forms.",
                extra=[("deaths.vec", "vector", deaths), ("exposure.vec", "vector", exposure)],
                info={"lambda": 10.0 ** e, "order_of_differences": 3})


# ==== category 5: inverse problems and integer systems =================================================================

def hansen(S):
    """The discretizations of Regularization Tools, formula by formula, with PREC bits.

    b.vec is A x*, rounded once, so that x* solves the system of the files.  For baart and phillips the package gives
    instead the integral of the exact right-hand side: it differs from A x* by the discretization error, and is kept
    in b_integral.vec.
    """
    pi = arb.pi()

    def baart(n):
        h, k = pi / (2 * n), pi / n
        s = [h * i for i in range(n + 1)]

        def part(c):                             # integral of exp(s c) over each interval of s
            if c == 0:
                return [h] * n
            t = [(v * c).exp() for v in s]
            return [(v - u) / c for u, v in zip(t, t[1:])]

        # Simpson's rule in t; the half-way value of cos(t) at t = pi/2 is an exact zero.
        value = lambda j: arb(0) if 2 * j == n else (k * to_arb(j)).cos()
        ends = [part(value(Fraction(j))) for j in range(n + 1)]
        mids = [part(value(Fraction(2 * j + 1, 2))) for j in range(n)]
        c = 1 / (3 * arb(2).sqrt())
        A = [[c * (ends[j][i] + 4 * mids[j][i] + ends[j + 1][i]) for j in range(n)] for i in range(n)]
        q = [arb(1)] + [(h * i / 2).sinh() / (h * i / 2) for i in range(1, 2 * n + 1)]
        b = [h.sqrt() / 3 * (q[2 * i] + 4 * q[2 * i + 1] + q[2 * i + 2]) for i in range(n)]
        x = [((k * j).cos() - (k * (j + 1)).cos()) / k.sqrt() for j in range(n)]
        return A, x, b

    def shaw(n):
        h = pi / n
        t = [-pi / 2 + h * fmpq(2 * i + 1, 2) for i in range(n)]
        co, psi = [v.cos() for v in t], [pi * v.sin() for v in t]

        def entry(i, j):
            if i + j == n - 1:                   # sin(u)/u = 1 at u = 0
                return h * (co[i] + co[j]) ** 2
            u = psi[i] + psi[j]
            return h * ((co[i] + co[j]) * u.sin() / u) ** 2

        x = [2 * (-6 * (v - fmpq(4, 5)) ** 2).exp() + (-2 * (v + fmpq(1, 2)) ** 2).exp() for v in t]
        return [[entry(i, j) for j in range(n)] for i in range(n)], x, None

    def phillips(n):
        h, q, c = arb(12) / n, n // 4, pi / 3
        co = [(4 * pi * i / n).cos() for i in range(-1, q + 1)]
        r = [h + 9 / (h * pi ** 2) * (2 * co[i + 1] - co[i] - co[i + 2]) for i in range(q)]
        r += [h / 2 + 9 / (h * pi ** 2) * ((4 * pi / n).cos() - 1)] + [arb(0)] * (n - q - 1)
        # primitive of the right-hand side g(s), for s >= 0
        G = lambda t: t * (6 - t / 2) + ((3 - t / 2) * (c * t).sin() - 2 / c * ((c * t).cos() - 1)) / c
        half = [(G(h * (i + 1)) - G(h * i)) / h.sqrt() for i in range(n // 2)]
        up = [(h + ((c * h * (i + 1)).sin() - (c * h * i).sin()) / c) / h.sqrt() for i in range(q)]
        x = [arb(0)] * q + up[::-1] + up + [arb(0)] * q
        return [[r[abs(i - j)] for j in range(n)] for i in range(n)], x, half[::-1] + half

    def gravity(n):
        d = fmpq(1, 4)
        t = [arb(fmpq(2 * i + 1, 2 * n)) for i in range(n)]
        A = [[d / n / ((d * d + (u - v) ** 2) ** 3).sqrt() for v in t] for u in t]
        return A, [(pi * v).sin() + (2 * pi * v).sin() / 2 for v in t], None

    problems = {
        "baart": (baart, "Baart M.L., IMA J. Numer. Anal. 2 (1982) 241-247",
                  "exp(s cos t) on [0, pi/2] x [0, pi], solution sin t; Galerkin"),
        "shaw": (shaw, "Shaw C.B., J. Math. Anal. Appl. 37 (1972) 83-112",
                 "image restoration, solution with two humps; midpoint rule"),
        "phillips": (phillips, "Phillips D.L., J. ACM 9 (1962) 84-97",
                     "convolution on [-6, 6]; Galerkin.  Only mildly ill conditioned"),
        "gravity": (gravity, "Wing G.M., A Primer on Integral Equations of the First Kind, SIAM 1991",
                    "gravity surveying at depth 0.25, example 1; midpoint rule")}
    for name, (f, source, what) in problems.items():
        for n in (16, 32, 64, 128):
            A, x, given = f(n)
            M = arb_mat(A)
            b = dot_rhs(M, x)
            extra, info = [], {"n": n}
            if given:
                g = np.array([float(v) for v in given])
                extra = [("b_integral.vec", "vector", g)]
                info["relative_distance_of_b_integral"] = significant(
                    float(np.linalg.norm(g - b) / np.linalg.norm(b)), 3)
            yield instance(f"c5_{name}_n{n}", "Discrete inverse problems", f"{HANSEN}, function {name}; {source}",
                           HANSEN_URL, rounded(M), b, f"Fredholm equation of the first kind: {what}.  The singular "
                           "values decay without a gap, so the rank found depends on the tolerance alone",
                           [MHR, MH, LX, LS], x=x, truth="exact_analytic",
                           detail="Exact solution of the integral equation, discretized as in the package; b = A x*",
                           extra=extra, info=info)


def integer_problems():
    """(name, domain, citation, url, why, A, b): b is None for a homogeneous problem with one species fixed."""
    aardal = ("Aardal K., Lenstra A.K., Hurkens C., An algorithm for solving a diophantine equation with lower and "
              "upper bounds on the variables, Utrecht UU-CS-1997-40")
    aardal_url = "https://ics-archive.science.uu.nl/research/techreps/repo/CS-1997/1997-40.pdf"
    yield ("aardal_example2", "Integer systems from the literature", aardal + ", example 2", aardal_url,
           "Small system with known solutions within bounds, (0, 2, 4, 1, 3, 5) among them",
           [[6, 1, 3, 3, 0, 0], [0, 0, 0, 0, 2, 1], [0, 0, 4, 1, 0, 2]], [17, 11, 27])
    yield ("aardal_video", "Integer systems from the literature", aardal + ", example 1", aardal_url,
           "One equation from the design of video signal processors, with coefficients of very different sizes",
           [[3000000, 2999870, 6722, 6720, 15]], [103329757])
    for name, a, b in (("cuww1", [12223, 12224, 36674, 61119, 85569], 89643481),
                       ("cuww5", [13429, 26850, 26855, 40280, 40281, 53711, 53714, 67141], 45094583)):
        yield (name, "Integer systems from the literature",
               "Cornuejols G., Urbaniak R., Weismantel R., Wolsey L., Decomposition of integer programs and of "
               "generating sets, ESA 1997, LNCS 1284, 92-103; coefficients as in arXiv:math/0406284, table 4.6",
               "https://arxiv.org/abs/math/0406284",
               "The right-hand side is the Frobenius number: integer solutions exist, but none with x >= 0",
               [a], [b])
    A = [[120, -279, 645, 156, -861, 2], [344, 938, -111, 434, 595, 819], [-50, 883, 968, 847, 302, 934]]
    yield ("golpar_raboky_71", "ABS literature",
           "Golpar-Raboky E., Mahdavi-Amiri N., Diophantine quadratic equation and Smith normal form using scaled "
           "extended integer ABS algorithms, J. Optim. Theory Appl. 152 (2012) 75-96, example 7.1",
           "https://doi.org/10.1007/s10957-011-9911-6",
           "Matrix of the integer ABS papers.  The right-hand side, A (1, ..., 1), is ours", A, [sum(r) for r in A])
    # Chemistry: rows = elements (and charge), columns = species.  One coefficient is fixed, the others are unknown.
    thorne = [[7, 0, 0, 2, 0, 0, 0, 0], [66, 0, 0, 0, 0, 0, 1, 0], [96, 0, 1, 0, 0, 0, 0, 2],
              [42, 0, 0, 0, 0, 1, 0, 0], [24, 4, 0, 7, 0, 2, 3, 1], [0, 1, 0, 0, 1, 0, 0, 0],
              [0, -1, 1, -2, 2, 0, -1, 0]]
    for amount, tail in ((1879, "integer balance exists"), (1, "a balance exists only with fractions")):
        yield (f"permanganate_water{amount}", "Stoichiometry",
               "Thorne L.R., An innovative approach to balancing chemical-reaction equations, arXiv:1110.4321, "
               "equation 4; from Stout R., J. Chem. Educ. 72 (1995) 1125", "https://arxiv.org/abs/1110.4321",
               "10 Cr7N66H96C42O24 + 1176 MnO4- + 2798 H+ = 35 Cr2O7-- + 1176 Mn++ + 420 CO2 + 660 NO3- + 1879 H2O; "
               f"here the coefficient of water is fixed to {amount}: {tail}.  Negative unknowns are products",
               [r[:-1] for r in thorne], [r[-1] * amount for r in thorne])
    perchloric = [[1, 0, 1, 0, 0, 0, 0, 2], [4, 1, 1, 2, 0, 0, 0, 0], [1, 1, 0, 0, 2, 1, 1, 0],
                  [4, 3, 0, 1, 1, 1, 2, 0]]
    yield ("perchloric_acid", "Stoichiometry",
           "Zhang Z., Zhang X., Zhao Y.X., Yang S.A., Balancing chemical equations: form the perspective of Hilbert "
           "basis, arXiv:2410.06023, "
           "equation 11", "https://arxiv.org/abs/2410.06023",
           "Production of perchloric acid: several independent reactions, so the integer null space has dimension 4 "
           "once one molecule of HClO4.2H2O is fixed.  Negative unknowns are products", perchloric, [1, 5, 0, 6])
    # Cutting stock: all the maximal patterns, that is those whose waste is smaller than the smallest width.
    widths, demand, roll = [45, 36, 31, 14], [97, 610, 395, 211], 100

    def patterns(k, left):
        if k == len(widths):
            return [()] if left < min(widths) else []
        return [(q,) + p for q in range(left // widths[k], -1, -1) for p in patterns(k + 1, left - q * widths[k])]

    P = [list(r) for r in zip(*patterns(0, roll))]
    for lot in (1, 10):
        yield (f"cutting_stock_lot{lot}", "Production planning",
               "Gilmore P.C., Gomory R.E., A linear programming approach to the cutting stock problem, Oper. Res. 9 "
               "(1961) 849-859 and 11 (1963) 863-888; data of the model CUTSTOCK of the GAMS library",
               "https://www.gams.com/latest/gamslib_ml/libhtml/gamslib_cutstock.html",
               "Rolls of width 100, pieces of 45, 36, 31 and 14, all the maximal patterns, demand met exactly"
               + ("" if lot == 1 else f"; each pattern is cut in lots of {lot} rolls (our addition), so no integer "
                                      "solution exists"), [[lot * v for v in r] for r in P], demand)
    # Dedicated portfolio: bonds (columns) and yearly payments (rows).
    flows = [[10, 7, 8, 6, 7, 5, 10, 8, 7, 100], [10, 7, 8, 6, 7, 5, 10, 8, 107, 0], [10, 7, 8, 6, 7, 5, 110, 108, 0, 0],
             [10, 7, 8, 6, 7, 105, 0, 0, 0, 0], [10, 7, 8, 106, 107, 0, 0, 0, 0, 0], [110, 107, 108, 0, 0, 0, 0, 0, 0, 0]]
    for lot in (1, 1000):
        yield (f"cash_flow_lot{lot}", "Cash-flow matching",
               "Cornuejols G., Tutuncu R., Optimization Methods in Finance, Cambridge 2007, chapter 3 (dedication); data "
               "from the AMPL notebook of the chapter",
               "https://ampl.com/colab/notebooks/optimization-methods-in-finance-chapter-3.html",
               "Ten bonds that must pay the liabilities of six years to the cent, with whole bonds"
               + ("" if lot == 1 else f"; bonds are traded in lots of {lot} (our addition), so no integer solution "
                                      "exists"),
               [[lot * v for v in r] for r in flows], [100, 200, 800, 100, 800, 1200])


def diophantine(S):
    for name, domain, citation, url, why, A, b in integer_problems():
        sol = solve_integer(A, b)
        assert sol["real"]
        M = integers(A)
        extra = [("nullspace.mtx", "matrix", integers(sol["basis"]))] if sol["basis"] else []
        info = {"integer_solution_exists": sol["x"] is not None, "dimension_of_null_space": len(sol["basis"])}
        common = dict(truth="integer_exact", kind="diophantine", info=info)
        if sol["x"] is not None:
            yield instance(f"c5_int_{name}", domain, citation, url, M, b, why, [IABS, LX], x=sol["x"], extra=extra,
                           detail="An integer solution; all the others are x + N'q, with q any integer vector and N = "
                                  "nullspace.mtx (rows: a basis of the lattice, reduced by LLL)", **common)
        else:
            y = sol["certificate"]
            extra.append(("certificate.json", "json", [str(v) for v in y]))
            entry, good = instance(
                f"c5_int_{name}", domain, citation, url, M, b, why, [IABS, LX], extra=extra,
                detail="No integer solution: certificate.json is a rational y with y'A integer and y'b not integer.  "
                       "x_real.vec is the real solution of minimum norm.", **common)
            # There is no exact integer solution: call the real one by its name.
            old = ROOT / entry["files"].pop("x_exact")
            old.replace(old.with_name("x_real.vec"))
            entry["files"]["x_real"] = f"data/c5_int_{name}/x_real.vec"
            entry["sha256"]["x_real"] = entry["sha256"].pop("x_exact")
            yield entry, good


# ==== the whole suite ================================================================================================

LPS = ("afiro", "sc50a", "adlittle", "blend", "share2b", "brandy")
TASKS = {
    "c1_lauchli": (lauchli,), "c1_pei": (pei,), "c1_hilbert_pascal": (hilbert_pascal,), "c1_kahan": (kahan,),
    "c1_bergamo": (bergamo,), "c1_synthetic_rank": (synthetic_rank,), "c2_nist": (nist,),
    "c2_harwell_boeing": (harwell_boeing,), **{f"c3_{t}": (netlib, t) for t in LPS},
    "c3_markowitz_1": (markowitz, "eurostoxx", 264), "c3_markowitz_2": (markowitz, "ftse", 264),
    "c3_markowitz_3": (markowitz, "ftse", 81), "c4_claims": (claims,), "c4_graduation": (graduation,),
    "c5_hansen": (hansen,), "c5_diophantine": (diophantine,)}


def run(task):
    start = time.time()
    f, *args = TASKS[task]
    result = list(f(Sources(DATA / "raw"), *args))
    print(f"{task}: {len(result)} problems, {time.time() - start:.0f} s", flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--only", default="", help="run only the tasks whose name contains this text")
    parser.add_argument("--jobs", type=int, default=4)
    options = parser.parse_args()
    tasks = [t for t in TASKS if options.only in t]
    source = Sources(DATA / "raw")
    for name in FILES:                        # first, so that the processes do not download the same file twice
        source.get(name)
    # The longest first, for a good balance; the order of the manifest does not depend on it.
    order = sorted(tasks, key=lambda t: t not in ("c3_brandy", "c1_bergamo", "c3_share2b", "c5_hansen"))
    with ProcessPoolExecutor(options.jobs) as pool:
        done = dict(zip(order, pool.map(run, order)))
    results = [r for t in tasks for r in done[t]]
    bad = [entry["id"] for entry, good in results if not good]
    if bad:
        sys.exit(f"residual larger than expected: {', '.join(bad)}")
    if options.only:
        return
    path = ROOT / "manifest.json"
    before = {e["id"]: e["sha256"] for e in json.loads(path.read_text())["instances"]} if path.exists() else {}
    entries = [entry for entry, _ in results]
    changed = [e["id"] for e in entries if before and before.get(e["id"]) != e["sha256"]]
    path.write_text(json.dumps({
        "name": "ABS benchmark suite", "format": 1, "instances_count": len(entries),
        "generated_by": "benchmarks_suite/scripts/fetch_and_generate.py", "precision_bits": PREC,
        "instances": entries}, indent=1) + "\n")
    print(f"{len(entries)} problems in {path}")
    print(f"different from the previous manifest: {', '.join(changed)}" if changed else
          "same files as in the previous manifest" if before else "new manifest")
    import report
    report.main()


if __name__ == "__main__":
    main()
