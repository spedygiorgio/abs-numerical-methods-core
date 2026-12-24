#!/usr/bin/env python3
"""Check every file of the suite against manifest.json.  Needs numpy and scipy only.

It shares no code with the generator: the files are read with scipy, the residuals are computed with exactly rounded
scalar products, the integer problems are verified with Python integers.  Exit status 0 only if everything is right.

    python benchmarks_suite/scripts/validate.py [--verbose]
"""
import hashlib
import json
import math
import sys
import warnings
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy.io

ROOT = Path(__file__).resolve().parent.parent
UNIT = 2.0 ** -53
KINDS = {"square", "overdetermined", "underdetermined", "rank_deficient", "diophantine", "incremental"}
TRUTHS = {"exact_analytic", "nist_certified", "svd_f64_reference", "integer_exact"}
KEYS = ("id category domain source_citation url problem_type rows cols true_rank cond_2_approx "
        "recommended_abs_variants ground_truth_type files sha256").split()


def exact_dot(u, v):
    """Scalar product rounded once."""
    return float(sum(Fraction(s) * Fraction(t) for s, t in zip(u, v)))


dot = getattr(math, "sumprod", exact_dot)                        # Python 3.12 and later have it, much faster


def read_matrix(path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")                         # future change of the type returned by mmread
        M = scipy.io.mmread(path)
    return M.toarray() if hasattr(M, "toarray") else np.asarray(M)


def read_vector(path, kind=float):
    return [kind(t) for t in Path(path).read_text().split()]


def residual(A, x, b):
    """b - A x, each entry with one rounding."""
    x = [float(v) for v in x]
    out = []
    for row, bi in zip(A.astype(float), b):
        j = np.flatnonzero(row)
        out.append(dot([*row[j].tolist(), 1.0], [*(-x[k] for k in j), float(bi)]))
    return np.array(out)


class Problem(Exception):
    pass


def need(condition, text):
    if not condition:
        raise Problem(text)


def check(e):
    """Raises Problem, or returns the ratio residual / tolerance (None without a tolerance)."""
    for key in KEYS:
        need(key in e, f"the manifest has no {key}")
    need(e["problem_type"] in KINDS and e["ground_truth_type"] in TRUTHS, "unknown type")
    paths = {k: ROOT / v for k, v in e["files"].items()}
    need(set(paths) == set(e["sha256"]), "files and checksums do not correspond")
    for key, path in paths.items():
        need(path.exists(), f"{path} is missing")
        need(hashlib.sha256(path.read_bytes()).hexdigest() == e["sha256"][key], f"{path}: wrong checksum")

    A, m, n = read_matrix(paths["A"]), e["rows"], e["cols"]
    need(A.shape == (m, n), f"A is {A.shape}")
    need(np.isfinite(A).all() and np.count_nonzero(A) == e["nonzeros"], "entries of A")
    need(0 < e["true_rank"] <= min(m, n), "rank")
    b = read_vector(paths["b"])
    x = read_vector(paths["x_exact" if "x_exact" in paths else "x_real"])
    need(len(b) == m and len(x) == n and np.isfinite(b).all() and np.isfinite(x).all(), "vectors")

    r = residual(A, x, b)
    size, tolerance = float(np.linalg.norm(r)), e["residual_tolerance"]
    scale = float(np.linalg.norm(A.astype(float)))
    if e["consistent"]:
        need(size <= tolerance, f"residual {size:.2e}, tolerance {tolerance:.2e}")
        ratio = size / tolerance
    else:
        # Least squares: the residual is that of the manifest, and is orthogonal to the columns of A.
        need(abs(size - e["residual_2_of_x_exact"]) <= 1e-9 * size + tolerance, f"residual {size:.6e}")
        gradient = float(np.linalg.norm([dot(col, r.tolist()) for col in A.astype(float).T.tolist()]))
        bound = scale * (tolerance + 8 * UNIT * size)
        need(gradient <= bound, f"A'r is {gradient:.2e}, expected at most {bound:.2e}")
        ratio = gradient / bound
    if e["problem_type"] == "rank_deficient" and e["cond_2_approx"] < 1e12:
        # Minimum norm: x has no component in the null space, that is outside the first singular vectors.
        V = np.linalg.svd(A.astype(float))[2][:e["true_rank"]]
        away = np.linalg.norm(x - V.T @ (V @ x)) / np.linalg.norm(x)
        need(away < 1e-14 * e["cond_2_approx"] + 1e-13, f"x is not of minimum norm: {away:.1e}")
    if e["ground_truth_type"] == "nist_certified":
        certified = json.loads(paths["certified"].read_text())
        need(certified["estimates"] == x, "x differs from the certified estimates")
        rss = certified["residual_sum_of_squares"]
        need(abs(size ** 2 - rss) <= 1e-9 * rss + tolerance ** 2, f"sum of squares {size ** 2}, certified {rss}")
    if e["ground_truth_type"] == "integer_exact":
        check_integer(e, paths, A, b)
    if e["problem_type"] == "incremental":
        check_incremental(paths, A, b, x)
    return ratio


def check_integer(e, paths, A, b):
    """Everything here is exact."""
    A, b = [[int(v) for v in row] for row in A], [int(v) for v in b]
    if "nullspace" in paths:
        N = [[int(v) for v in row] for row in read_matrix(paths["nullspace"])]
        need(len(N) == e["cols"] - e["true_rank"] == np.linalg.matrix_rank(np.array(N, float)), "size of the null space")
        need(all(sum(s * t for s, t in zip(row, v)) == 0 for row in A for v in N), "A N' is not zero")
    if e["details"]["integer_solution_exists"]:
        x = read_vector(paths["x_exact"], int)
        need([sum(s * t for s, t in zip(row, x)) for row in A] == b, "A x is not b")
    else:
        y = [Fraction(t) for t in json.loads(paths["certificate"].read_text())]
        need(all(sum(s * t for s, t in zip(y, col)).denominator == 1 for col in zip(*A)), "y'A is not integer")
        need(sum(s * t for s, t in zip(y, b)).denominator != 1, "y'b is an integer: the certificate proves nothing")


def check_incremental(paths, A, b, x):
    Q, C, steps = (read_matrix(paths[t]) for t in ("Q", "C", "x_steps"))
    d = read_vector(paths["d"])
    n, k = len(Q), len(C)
    need(np.array_equal(A, np.block([[Q, C.T], [C, np.zeros((k, k))]])) and b == [0.0] * n + d, "A, b and Q, C, d")
    need(len(json.loads(paths["constraints"].read_text())) == k and steps.shape == (n, k), "number of steps")
    for i in range(k):
        r = residual(C[:i + 1], steps[:, i], d[:i + 1])
        bound = 4 * UNIT * (np.linalg.norm(C[:i + 1]) * np.linalg.norm(steps[:, i]) + np.linalg.norm(d[:i + 1]))
        need(np.linalg.norm(r) <= bound, f"step {i + 1} does not satisfy its constraints")
    need(steps[:, -1].tolist() == x[:n], "the last step is not the final solution")


def main():
    entries = json.loads((ROOT / "manifest.json").read_text())["instances"]
    need(len({e["id"] for e in entries}) == len(entries), "repeated names")
    failed, worst = [], (0.0, "")
    for e in entries:
        try:
            ratio = check(e)
            worst = max(worst, (ratio, e["id"]))
            if "--verbose" in sys.argv:
                print(f"ok      {e['id']:44s} residual / tolerance = {ratio:.2g}")
        except (Problem, OSError, ValueError, KeyError) as error:
            failed.append(e["id"])
            print(f"FAILED  {e['id']}: {type(error).__name__} {error}")
    print(f"{len(entries) - len(failed)} of {len(entries)} problems are right; "
          f"largest residual / tolerance {worst[0]:.2g} ({worst[1]})")
    return bool(failed)


if __name__ == "__main__":
    sys.exit(main())
