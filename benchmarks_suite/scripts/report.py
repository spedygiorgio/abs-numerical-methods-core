"""Write BENCHMARK_REPORT.md from manifest.json (called by fetch_and_generate.py; can also be run alone)."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TITLES = {1: "Classical ill-conditioned matrices and ABS literature", 2: "Ill-conditioned regression on real data",
          3: "Linear programming and portfolio selection", 4: "Actuarial problems",
          5: "Discrete inverse problems and integer systems"}

INTRODUCTION = """# ABS benchmark suite: numerical profile

This file is written by `scripts/report.py` from `manifest.json`: do not edit it by hand. How to generate the files, the
meaning of the fields, the sources and the known limits are in [README.md](README.md).

**{count} problems**: {kinds}.

## How to read the tables

* **size** is rows x columns, **rank** the theoretical rank of the problem.
* **kappa** is the condition number in the 2-norm of the matrix in the file: largest singular value divided by the
  smallest one that is not zero in theory. Above 1e10 it is computed with {bits} bits, because in doubles it would be
  wrong. A second number in brackets is the condition number before the entries were rounded to double, when it differs.
* **SVD rank** is the rank that `numpy.linalg.matrix_rank` finds with its default tolerance, when it differs.
* **floor** is the relative error (infinity norm) between `x_exact` and the exact solution of the *rounded* system in
  the files. **No method can be blamed for an error of this size**: only errors well above the floor say something about
  the method. A dash means that the comparison does not apply (rounding has raised the rank, the matrix
  is large, or `x_exact` is one of many integer solutions).
"""

METRICS = """## What to record when running a method

| Metric | Formula | Remarks |
|---|---|---|
| forward error | norm_inf(x - x*) / norm_inf(x*) | compare with the **floor** column; for the integer problems check A x = b exactly instead, because x is not unique |
| normalized residual | norm_2(A x - b) / (norm_F(A) norm_2(x) + norm_2(b)) | for the problems without exact solution (`consistent: false`) use norm_2(A'(A x - b)) / (norm_F(A) (norm_F(A) norm_2(x) + norm_2(b))), and compare norm_2(A x - b) with `residual_2_of_x_exact` |
| orthogonality of the null space (ABS) | norm_F(A H') | divide by norm_F(A) norm_F(H) to compare different problems; H is the final Abaffian, or the basis of the null space |
| rank | estimated and true | always with the tolerance used; the methods must not receive the true rank |
| time | total, and for each added constraint | median of at least 5 runs, one thread, same process for all the methods |
| memory | peak | in a separate process for each method (`resource.getrusage`, field `ru_maxrss`) |

For the incremental problems record all of these after each constraint: column k of `x_steps.mtx` is the solution after
k constraints. The baseline factorizes the whole system again at each step.
"""


def number(v):
    if v is None:
        return "-"
    if v == 0 or 1e-3 <= abs(v) < 1e4:
        return f"{v:.3g}" if abs(v) < 1000 else f"{v:.0f}"
    mantissa, exponent = f"{v:.0e}".split("e")
    return f"{mantissa}e{int(exponent)}"


def main():
    data = json.loads((ROOT / "manifest.json").read_text())
    entries = data["instances"]
    kinds = {}
    for e in entries:
        kinds[e["problem_type"]] = kinds.get(e["problem_type"], 0) + 1
    out = [INTRODUCTION.format(count=len(entries), bits=data["precision_bits"],
                               kinds=", ".join(f"{v} {k.replace('_', ' ')}" for k, v in kinds.items()))]
    for category, title in TITLES.items():
        out += [f"## {category}. {title}\n",
                "| Problem | Type | Size | Rank | SVD rank | kappa | Density | Floor | Why it matters for ABS methods |",
                "|---|---|---|---|---|---|---|---|---|"]
        said = {}
        for e in (e for e in entries if e["category"] == category):
            kappa = number(e["cond_2_approx"])
            if "cond_2_before_rounding" in e:
                before = number(e["cond_2_before_rounding"])
                kappa += f" ({before})" if before != kappa else ""
            svd = e["rank_estimated_by_svd_f64"]
            why = e["relevance"].replace("|", "\\|")
            # A sentence is written once, then the table refers to the first problem that has it.
            text = f"as `{said[why]}`" if why in said else why
            said.setdefault(why, e["id"])
            out.append(f"| `{e['id']}` | {e['problem_type'].replace('_', ' ')} | {e['rows']} x {e['cols']} | "
                       f"{e['true_rank']} | {svd if svd != e['true_rank'] else ''} | {kappa} | "
                       f"{e['density']:.2g} | {number(e['x_error_from_rounded_data'])} | {text} |")
        out.append("")
    out.append(METRICS)
    (ROOT / "BENCHMARK_REPORT.md").write_text("\n".join(out))


if __name__ == "__main__":
    main()
