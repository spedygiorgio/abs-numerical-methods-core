#!/usr/bin/env python3
"""Run ABSPACK and the LAPACK baselines on the whole suite and write RESULTS.md and results.json.

Needs the Python package of the library (https://github.com/spedygiorgio/abs-numerical-methods-python), numpy and
scipy, and the files written by fetch_and_generate.py.

    python benchmarks_suite/scripts/run_methods.py [--rounds 7]

No method receives the true rank, and the tolerances are the defaults of ABSPACK and of NumPy.  Every method runs in this process
on one thread; the methods alternate, so that a slow moment of the machine does not damage only one of them.
"""
import argparse
import json
import os
import platform
import time
import warnings
from pathlib import Path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"                                   # before NumPy is imported

import abspack
import numpy as np
import scipy
import scipy.linalg as la

from validate import ROOT, read_matrix, read_vector, residual



# ---- the methods: each returns (x, rank), with rank None when the method does not compute it ----------------------------

def normal_equations(A, b):
    """Least squares by Cholesky on A'A, or minimum norm by Cholesky on A A'."""
    if A.shape[0] >= A.shape[1]:
        return la.cho_solve(la.cho_factor(A.T @ A), A.T @ b), None
    return A.T @ la.cho_solve(la.cho_factor(A @ A.T), b), None


def lapack_lstsq(driver):
    def f(A, b):
        # NumPy's threshold on the rank: that of SciPy, without the size of the matrix, is too small for LAPACK's own
        # rounding errors, and would make LAPACK look worse than it is.
        x, _, rank, _ = la.lstsq(A, b, cond=max(A.shape) * np.finfo(float).eps, lapack_driver=driver)
        return x, rank
    return f


def refined(A, b):
    result = abspack.lstsq_refined(A, b)
    return result.x, result.rank


def first_two(function):
    def f(A, b):
        result = function(A, b)
        return result.x, result.rank
    return f


# name: (function, what it gives when the solutions are many, condition on the problem)
METHODS = {
    "ABS implicit LX": (first_two(abspack.solve), "basic", lambda e: e["consistent"]),
    "ABS modified Huang": (first_two(abspack.minnorm), "minimum norm", lambda e: e["consistent"]),
    "ABS least squares": (first_two(abspack.lstsq), "minimum norm", lambda e: True),
    "ABS least squares, refined": (refined, "minimum norm", lambda e: e["true_rank"] == min(e["rows"], e["cols"])),
    "LAPACK LU": (lambda A, b: (la.solve(A, b), None), "", lambda e: "lapack_lu" in e["baselines"]),
    "LAPACK Cholesky": (lambda A, b: (la.solve(A, b, assume_a="pos"), None), "",
                        lambda e: "lapack_cholesky" in e["baselines"]),
    "LAPACK QR with pivoting": (lapack_lstsq("gelsy"), "minimum norm", lambda e: True),
    "LAPACK SVD": (lapack_lstsq("gelsd"), "minimum norm", lambda e: True),
    "normal equations": (normal_equations, "minimum norm", lambda e: e["rows"] != e["cols"]),
}


def attempt(function, A, b):
    """(x, rank, seconds, name of the error)."""
    start = time.perf_counter()
    try:
        x, rank = function(A, b)
        failure = None
    except (np.linalg.LinAlgError, ValueError) as error:         # AbspackError is a LinAlgError
        x, rank, failure = None, None, type(error).__name__
    return x, rank, time.perf_counter() - start, failure


def measure(e, rounds):
    """All the methods on one problem with a real solution."""
    A = np.asfortranarray(read_matrix(ROOT / e["files"]["A"]).astype(float))
    b, x_exact = (np.array(read_vector(ROOT / e["files"][k])) for k in ("b", "x_exact"))
    usable = {name: m for name, m in METHODS.items() if m[2](e)}
    times = {name: [] for name in usable}
    results = {}
    for _ in range(rounds):
        for name, (function, _, _) in usable.items():
            x, rank, seconds, failure = attempt(function, A, b)
            times[name].append(seconds)
            results[name] = x, rank, failure
    out = {}
    for name, (x, rank, failure) in results.items():
        row = {"seconds": float(np.median(times[name])), "rank": None if rank is None else int(rank)}
        if failure:
            row["failure"] = failure
        else:
            r = residual(A, x, b)
            scale = np.linalg.norm(A) * np.linalg.norm(x) + np.linalg.norm(b)
            row["residual"] = float(np.linalg.norm(r) / scale if e["consistent"] else
                                    np.linalg.norm(A.T @ r) / (np.linalg.norm(A) * scale))
            # A basic solution is as good as the one of minimum norm, but it is another one.
            if usable[name][1] != "basic" or e["true_rank"] == e["cols"]:
                row["error"] = float(np.max(np.abs(x - x_exact)) / np.max(np.abs(x_exact)))
        out[name] = row
    if e["true_rank"] < e["cols"]:                               # null space: ABS and SVD
        for name, basis in (("ABS", abspack.nullspace), ("SVD", la.null_space)):
            Z = basis(A)
            product = np.linalg.norm(A) * np.linalg.norm(Z)
            out[f"null space, {name}"] = {"dimension": Z.shape[1], "orthogonality": float(
                np.linalg.norm(A @ Z) / product) if product else None}
    return out


def measure_integer(e):
    A = read_matrix(ROOT / e["files"]["A"]).astype(np.int64)
    b = np.array(read_vector(ROOT / e["files"]["b"], int), dtype=np.int64)
    start = time.perf_counter()
    try:
        x, N, rank = abspack.isolve(A, b)
        answer = "solution"
    except abspack.NoIntegerSolutionError:
        answer = "no integer solution"
    seconds = time.perf_counter() - start
    out = {"answer": answer, "seconds": seconds}
    right = e["details"]["integer_solution_exists"] == (answer == "solution")
    if answer == "solution":
        big = A.astype(object)
        right = right and (big.dot(x.astype(object)) == b).all() and not big.dot(N.astype(object)).any()
        right = right and rank == e["true_rank"]
    out["right"] = bool(right)
    # What one would do without an integer method: round the solution in doubles.
    rounded = np.rint(np.linalg.lstsq(A.astype(float), b.astype(float))[0]).astype(np.int64)
    out["rounded_real_solution_is_right"] = bool((A @ rounded == b).all())
    return out


# ---- constraints added one at a time ------------------------------------------------------------------------------------

def incremental(e, rounds):
    """min w'Qw/2 with C w = d, after every new constraint.

    With Q = L L' and y = L'w it is the solution of minimum norm of (C L^-T) y = d, which the updating methods keep
    up to date.  The factor L is computed once and its time is not counted, for any of the methods that use it.
    """
    Q, C, steps = (read_matrix(ROOT / e["files"][k]) for k in ("Q", "C", "x_steps"))
    d = np.array(read_vector(ROOT / e["files"]["d"]))
    n, k = len(Q), len(C)
    L = la.cholesky(Q, lower=True)

    def row(i):
        return la.solve_triangular(L, C[i], lower=True, check_finite=False)

    def back(y):
        return la.solve_triangular(L, y, lower=True, trans=1, check_finite=False)

    def stream():
        s = abspack.Stream(n, "minnorm")
        for i in range(k):
            s.add(row(i), d[i])
            yield back(s.x)

    def kkt_abs():
        for i in range(1, k + 1):
            yield abspack.kkt(Q, np.zeros(n), C[:i], d[:i])[0]

    def kkt_lu():
        for i in range(1, k + 1):
            K = np.block([[Q, C[:i].T], [C[:i], np.zeros((i, i))]])
            yield la.solve(K, np.concatenate([np.zeros(n), d[:i]]))[:n]

    def qr_update():
        """QR factorization of the transposed rows, updated by SciPy.  The test on the dependent rows is ours."""
        a = row(0)
        F, R = la.qr(a[:, None])
        rhs = [d[0]]
        yield back(F[:, :1] @ la.solve_triangular(R[:1, :1], rhs, trans=1))
        for i in range(1, k):
            a = row(i)
            r = len(rhs)
            if np.linalg.norm(F[:, r:].T @ a) > 1e-10 * np.linalg.norm(a):
                F, R = la.qr_insert(F, R, a, r, which="col", check_finite=False)
                rhs.append(d[i])
                r += 1
            yield back(F[:, :r] @ la.solve_triangular(R[:r, :r], rhs, trans=1, check_finite=False))

    methods = {"ABS stream (update)": stream, "SciPy QR (update)": qr_update,
               "ABS KKT (from scratch)": kkt_abs, "LAPACK LU of the KKT matrix (from scratch)": kkt_lu}
    clocks = {name: [] for name in methods}
    errors, failures = {}, {}
    for _ in range(rounds):
        for name, f in methods.items():
            clock, error, failures[name] = [], [], None
            run = f()
            for i in range(k):
                start = time.perf_counter()
                try:
                    w = next(run)
                except np.linalg.LinAlgError as problem:
                    failures[name] = f"{type(problem).__name__} at constraint {i + 1}"
                    break
                clock.append(time.perf_counter() - start)
                error.append(float(np.max(np.abs(w - steps[:, i])) / np.max(np.abs(steps[:, i]))))
            clocks[name].append(clock)
            errors[name] = error
    return {name: {"seconds_total": float(np.median([sum(c) for c in clocks[name]])),
                   "seconds_per_constraint": np.median(np.array(clocks[name]), axis=0).tolist(),
                   "largest_error": max(errors[name]), "error_per_constraint": errors[name],
                   "constraints_done": len(errors[name]),
                   **({"failure": failures[name]} if failures[name] else {})} for name in methods}


# ---- report -------------------------------------------------------------------------------------------------------------

def short(v):
    return "" if v is None else f"{v:.0e}".replace("e-0", "e-").replace("e+0", "e").replace("e+", "e")


def milliseconds(v):
    return f"{1000 * v:.3g}"


def write_report(entries, results, machine):
    names = list(METHODS)
    out = ["# Results of ABSPACK and LAPACK on the suite\n",
           "Written by `scripts/run_methods.py`: do not edit by hand. The numbers behind the tables are in "
           "`results.json`.\n",
           f"{machine['processor']}, one thread, Python {machine['python']}, NumPy {machine['numpy']}, SciPy "
           f"{machine['scipy']}, ABSPACK {machine['abspack']}. Times change from one machine to another: only those "
           "of the same table can be compared.\n",
           "## Forward error\n",
           "norm_inf(x - x*) / norm_inf(x*). **Floor** is the error that the rounding of the stored data makes unavoidable "
           "(see BENCHMARK_REPORT.md). `!r` after a number: the method found the wrong rank r. A word: the method "
           "refused the problem. `basic`: the method returns another solution, not the one of minimum norm, and its "
           "normalized residual is given instead. Empty: the method does not apply.\n",
           "| Problem | kappa | Floor | " + " | ".join(names) + " |", "|---" * (len(names) + 3) + "|"]
    for e in entries:
        r = results[e["id"]]
        if "methods" not in r:
            continue
        cells = []
        for name in names:
            m = r["methods"].get(name)
            if m is None:
                cells.append("")
            elif "failure" in m:
                cells.append(m["failure"].replace("Error", ""))
            else:
                text = short(m["error"]) if "error" in m else f"basic, {short(m['residual'])}"
                wrong = m["rank"] is not None and m["rank"] != e["true_rank"]
                cells.append(text + (f" !{m['rank']}" if wrong else ""))
        out.append(f"| `{e['id']}` | {short(e['cond_2_approx'])} | {short(e['x_error_from_rounded_data'])} | "
                   + " | ".join(cells) + " |")

    out += ["\n## Time\n", "Milliseconds, median. Only the problems with at least 100 rows or columns: on the smaller ones "
            "the time is that of the Python calls.\n",
            "| Problem | Size | " + " | ".join(names) + " |", "|---" * (len(names) + 2) + "|"]
    for e in entries:
        r = results[e["id"]]
        if "methods" in r and max(e["rows"], e["cols"]) >= 100:
            out.append(f"| `{e['id']}` | {e['rows']} x {e['cols']} | " + " | ".join(
                milliseconds(r["methods"][n]["seconds"]) if n in r["methods"] and "failure" not in r["methods"][n]
                else "" for n in names) + " |")

    out += ["\n## Constraints added one at a time\n",
            "The new portfolio after every constraint. *Update* methods start from the Cholesky factor of the covariance "
            "matrix, whose time is not counted.\n",
            "| Problem | Constraints | Method | Total, ms | Last constraint, ms | Largest error | Remarks |",
            "|---|---|---|---|---|---|---|"]
    for e in entries:
        for name, m in results[e["id"]].get("incremental", {}).items():
            out.append(f"| `{e['id']}` | {e['details']['constraints']} | {name} | {milliseconds(m['seconds_total'])} | "
                       f"{milliseconds(m['seconds_per_constraint'][-1])} | {short(m['largest_error'])} | "
                       f"{m.get('failure', '')} |")

    out += ["\n## Null space\n", "norm_F(A Z) / (norm_F(A) norm_F(Z)), and the dimension when it is wrong.\n",
            "| Problem | True dimension | ABS | SVD |", "|---|---|---|---|"]
    for e in entries:
        m = results[e["id"]].get("methods", {})
        if "null space, ABS" in m:
            true = e["cols"] - e["true_rank"]
            cells = [(short(v["orthogonality"]) or "empty") + (f" !{v['dimension']}" if v["dimension"] != true else "")
                     for v in (m["null space, ABS"], m["null space, SVD"])]
            out.append(f"| `{e['id']}` | {true} | " + " | ".join(cells) + " |")

    out += ["\n## Integer systems\n",
            "`abspack.isolve`, checked in integer arithmetic: solution, basis of the null space and rank.\n",
            "| Problem | Integer solution | Answer | Right | Rounding the real solution works | ms |",
            "|---|---|---|---|---|---|"]
    for e in entries:
        m = results[e["id"]].get("integer")
        if m:
            yes = {True: "yes", False: "no"}
            out.append(f"| `{e['id']}` | {yes[e['details']['integer_solution_exists']]} | {m['answer']} | "
                       f"{yes[m['right']]} | {yes[m['rounded_real_solution_is_right']]} | {milliseconds(m['seconds'])} |")
    (ROOT / "RESULTS.md").write_text("\n".join(out) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rounds", type=int, default=7, help="repetitions of every measurement")
    rounds = parser.parse_args().rounds
    warnings.simplefilter("ignore")                              # LinAlgWarning: ill conditioning is the point here
    entries = json.loads((ROOT / "manifest.json").read_text())["instances"]
    results = {}
    for e in entries:
        if e["problem_type"] == "diophantine":
            results[e["id"]] = {"integer": measure_integer(e)}
        else:
            results[e["id"]] = {"methods": measure(e, rounds)}
        if e["problem_type"] == "incremental":
            results[e["id"]]["incremental"] = incremental(e, rounds)
    cpu = Path("/proc/cpuinfo")
    model = [t.split(":")[1].strip() for t in cpu.read_text().splitlines() if t.startswith("model name")] if (
        cpu.exists()) else []
    machine = {"processor": model[0] if model else platform.processor(), "python": platform.python_version(),
               "numpy": np.__version__, "scipy": scipy.__version__, "abspack": abspack.__version__, "rounds": rounds}
    (ROOT / "results.json").write_text(json.dumps({"machine": machine, "results": results}, indent=1) + "\n")
    write_report(entries, results, machine)


if __name__ == "__main__":
    main()
