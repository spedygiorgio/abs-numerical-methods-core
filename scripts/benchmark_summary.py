"""Tables from the CSV files written by benchmark_abspack and benchmark_matrices.

    python scripts/benchmark_summary.py time run1.csv run2.csv ...
    python scripts/benchmark_summary.py accuracy accuracy.csv

time: each file comes from one run of the program.  Inside a run, the methods are compared round by round and the median
ratio is taken; between runs, the table gives the median of these ratios and their range.  Two runs differ more than
the rounds of one run, because the memory is placed differently, so the range between runs is the honest error bar.

accuracy: how many matrices each method solves, and the matrices where the methods disagree.
Only the standard library is needed.
"""
import csv
import math
import sys
from collections import defaultdict
from statistics import median

REFERENCE = {"dsolve": "dgesv", "dminnorm": "dgesv", "dlstsq": "dgels"}


def time_table(files):
    runs = []                                    # one dictionary per file: (problem, m, n) -> method -> seconds by round
    for name in files:
        times = defaultdict(lambda: defaultdict(list))
        with open(name) as f:
            for r in csv.DictReader(f):
                times[r["problem"], int(r["m"]), int(r["n"])][r["method"]].append(float(r["seconds"]))
        runs.append(times)
    print("| Problem | m x n | Method | Seconds | LAPACK | Ratio | Range of the ratio | Runs |\n|---|---|---|---|---|---|---|---|")
    for key in sorted({k for r in runs for k in r}, key=lambda k: (k[0], k[2], k[1])):
        here = [r[key] for r in runs if key in r]
        for method in here[0]:
            other = REFERENCE.get(method)
            if other not in here[0]:
                continue
            ratios = [median(a / b for a, b in zip(h[method], h[other])) for h in here]
            print(f"| {key[0]} | {key[1]} x {key[2]} | `{method}` | {median(median(h[method]) for h in here):.3g} "
                  f"| {median(median(h[other]) for h in here):.3g} | {median(ratios):.2f} | {min(ratios):.2f} - {max(ratios):.2f} | {len(here)} |")


def accuracy_table(name):
    matrices = defaultdict(dict)
    with open(name) as f:
        for r in csv.DictReader(f):
            matrices[r["matrix"]][r["method"]] = r
    any_row = {k: next(iter(v.values())) for k, v in matrices.items()}
    # "Regular": square, and of full rank in both senses, so that every method has the same solution to find.
    regular = [k for k, r in any_row.items() if r["m"] == r["n"] == r["rank_unit_rows"]]
    print(f"{len(matrices)} matrices; {len(regular)} square with full rank once their rows have norm 1.\n")

    def number(k, method, field):
        r = matrices[k].get(method)
        v = float(r[field]) if r else math.nan
        return math.inf if math.isnan(v) else v

    print("Regular matrices: errors, and number of ranks judged less than n\n")
    print("| Method | Worst backward error | Median forward error | Forward error > 1e-3 | Rank < n |\n|---|---|---|---|---|")
    for method in ("dsolve", "dsolve 1e-14", "dminnorm", "dminnorm 1e-14", "dlstsq", "dlstsq 1e-14", "dgesv", "dgesvx", "dgelsd"):
        fe = [number(k, method, "forward") for k in regular]
        low = sum(0 <= int(matrices[k][method]["rank"]) < int(any_row[k]["n"]) for k in regular)
        print(f"| `{method}` | {max(number(k, method, 'backward') for k in regular):.1e} | {median(fe):.1e} "
              f"| {sum(e > 1e-3 for e in fe)} | {'' if method in ('dgesv', 'dgesvx') else low} |")

    print("\nForward error of dsolve against LAPACK: matrices in each class of the ratio\n")
    print("| Against | below 1/100 | 1/100 - 1/10 | 1/10 - 10 | 10 - 100 | above 100 |\n|---|---|---|---|---|---|")
    for tol in ("dsolve", "dsolve 1e-14"):
        for other in ("dgesv", "dgesvx"):
            count = [0] * 5
            for k in regular:
                # Differences below 1e-15 are rounding of the last digit.
                r = max(number(k, tol, "forward"), 1e-15) / max(number(k, other, "forward"), 1e-15)
                count[sum(r > t for t in (1e-2, 1e-1, 10, 100))] += 1
            print(f"| `{tol}` / `{other}` | " + " | ".join(map(str, count)) + " |")

    print("\nRanks that differ from the one of the singular values (rows as given, or with norm 1)\n")
    print("| Matrix | m x n | SVD | SVD, unit rows | cond, unit rows | `dsolve` | `dminnorm` | `dlstsq` | `dsolve` 1e-14 |\n|---|---|---|---|---|---|---|---|---|")
    for k, r in sorted(any_row.items()):
        ranks = [matrices[k][x]["rank"] for x in ("dsolve", "dminnorm", "dlstsq", "dsolve 1e-14")]
        if len({r["rank_svd"], r["rank_unit_rows"], *ranks}) > 1:
            print(f"| {k} | {r['m']} x {r['n']} | {r['rank_svd']} | {r['rank_unit_rows']} | {float(r['cond_unit_rows']):.0e} | " + " | ".join(ranks) + " |")


if __name__ == "__main__":
    if len(sys.argv) < 3 or sys.argv[1] not in ("time", "accuracy"):
        sys.exit(__doc__)
    time_table(sys.argv[2:]) if sys.argv[1] == "time" else accuracy_table(sys.argv[2])
