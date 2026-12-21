"""
Numerical companion of the note "PLSS is a scaled ABS method".

The note proves that, in exact arithmetic, the PLSS iteration of Brust and Saunders
(SIAM J. Sci. Comput. 45 (2023) A1012-A1037, arXiv:2207.07615) with nested sketches
S_k = [s_1, ..., s_k] and weight W produces the same iterates as the scaled ABS method of
Abaffy, Broyden and Spedicato with the "generalized Huang" parameters

        H_1 = W,     v_i = s_i,     z_i = w_i = A^T v_i .

This script checks the statement in floating point, iterate by iterate, for the sketch
families used in the PLSS papers (residuals, Gaussian, Kaczmarz rows, columns of A) and for
W = I and a diagonal W.  Two independent implementations are compared:

  (1) ABS       the textbook scaled ABS recursion with an explicit n x n Abaffian H_i
                (no reference to PLSS anywhere);
  (2) PLSS-def  the PLSS update written directly from its definition
                p_k = W A^T S_k (S_k^T A W A^T S_k)^{-1} S_k^T (b - A x_{k-1}).

Optional part 2 compares ABS with the authors' own Python code (plss_R, plss_RW2, plss_KZ)
from https://github.com/johannesbrust/PLSS.  That repository carries no licence file, so it is
NOT copied here.  To run part 2, clone it yourself (after reading it: it is third-party code
that this script imports and executes) and pass its path:
        git clone https://github.com/johannesbrust/PLSS /path/to/PLSS
        python3 verify_plss_abs.py /path/to/PLSS
The authors' solvers return only the final iterate, but can store the residual norm of every
iterate; part 2 compares those sequences and the final iterates.

Run:  python3 verify_plss_abs.py [path-to-PLSS-clone]        (needs numpy only)
Exit status is 0 when every comparison is within the tolerance printed at the end.
"""
import os
import sys

import numpy as np

EPS = np.finfo(float).eps
C_TOL = 1e4          # pass if  difference <= C_TOL * eps * kappa  (kappa: see plss_definition)
SEED = 2026


# ------------------------------------------------------------------------------------------
# (1) Scaled ABS class, generalized Huang parameters, explicit Abaffian.
#     Notation of the ABS papers: residual r_i = A x_i - b, step x_{i+1} = x_i - alpha_i p_i.
#     `sketch(i, x, rr)` returns the scaling vector v_i from the current point x and the
#     PLSS-signed residual rr = b - A x (so that both methods use literally the same vectors;
#     the ABS iteration is invariant under v_i -> c v_i, c != 0, so the sign is immaterial).
# ------------------------------------------------------------------------------------------
def abs_huang(A, b, W, sketch, steps, x1=None):
    m, n = A.shape
    x = np.zeros(n) if x1 is None else x1.copy()
    H = W.copy()                              # H_1 = W  (symmetric, nonsingular)
    iterates = []
    for i in range(steps):
        r = A @ x - b                         # ABS residual convention
        v = sketch(i, x, -r)                  # scaling vector v_i
        y = A.T @ v                           # y_i = A^T v_i
        s = H @ y                             # s_i = H_i A^T v_i
        z = y                                 # Huang: z_i = A^T v_i
        p = H.T @ z                           # p_i = H_i^T z_i
        alpha = (v @ r) / (v @ (A @ p))       # alpha_i = v_i^T r_i / v_i^T A p_i
        x = x - alpha * p                     # x_{i+1} = x_i - alpha_i p_i
        w = y                                 # Huang: w_i = A^T v_i
        H = H - np.outer(s, H.T @ w) / (w @ s)   # H_{i+1} = H_i - H_i A^T v_i w_i^T H_i / w_i^T H_i A^T v_i
        iterates.append(x.copy())
    return iterates


# ------------------------------------------------------------------------------------------
# (2) PLSS from its definition, nested sketches, weight W.  Residual r = b - A x (PLSS sign).
#     PLSS defines p_k as the minimum-norm correction in the norm ||B p||, W = (B^T B)^{-1}:
#         p_k = argmin ||B p||  subject to  S_k^T A p = S_k^T r_{k-1},
#     whose closed form is p_k = W A^T S_k (S_k^T A W A^T S_k)^{-1} S_k^T r_{k-1}.
#     We evaluate it without forming the Gram matrix (that would square the condition
#     number): with W = L L^T (Cholesky) and p = L q, q is the minimum Euclidean norm
#     solution of (L^T A^T S_k)^T q = S_k^T r_{k-1}, computed by numpy's SVD-based lstsq.
#     Also returns kappa = max_k cond(L^T A^T S_k D_k), D_k scaling the sketch columns to unit
#     norm (the iteration does not depend on that scaling), i.e. the conditioning of the
#     sketched problems, which bounds how closely two correct implementations can agree.
# ------------------------------------------------------------------------------------------
def plss_definition(A, b, W, sketch, steps, x0=None):
    m, n = A.shape
    x = np.zeros(n) if x0 is None else x0.copy()
    L = np.linalg.cholesky(W)                         # W must be symmetric positive definite
    S = np.zeros((m, 0))
    iterates, kappa = [], 1.0
    for k in range(steps):
        r = b - A @ x
        S = np.column_stack([S, sketch(k, x, r)])     # S_k = [S_{k-1}, s_k]
        M = L.T @ (A.T @ S)                           # n x k
        q = np.linalg.lstsq(M.T, S.T @ r, rcond=None)[0]
        x = x + L @ q                                 # x_k = x_{k-1} + p_k
        iterates.append(x.copy())
        kappa = max(kappa, np.linalg.cond(M / np.linalg.norm(S, axis=0)))
    return iterates, kappa


# ------------------------------------------------------------------------------------------
# (3) PLSS Algorithm 5.1 (residual sketches, W = I): the short recursion of the paper,
#     p_k = beta1 p_{k-1} + beta2 y_k with y_k = A^T c_k / ||c_k||, c_k = A x_k - b.
#     Written from the formulas of Brust and Saunders (2023), Section 5 and Algorithm 5.1 (arXiv version).
# ------------------------------------------------------------------------------------------
def plss_algorithm1(A, b, steps):
    n = A.shape[1]
    x = np.zeros(n)
    p = None
    iterates = []
    for k in range(steps):
        c = A @ x - b
        rho = np.linalg.norm(c)
        y = A.T @ (c / rho)
        if p is None:
            p = -(rho / (y @ y)) * y
        else:
            pp, py, yy = p @ p, p @ y, y @ y
            denom = (np.sqrt(pp * yy) - py) * (np.sqrt(pp * yy) + py)
            p = (rho * py / denom) * p - (rho * pp / denom) * y
        x = x + p
        iterates.append(x.copy())
    return iterates


def max_rel_diff(xs, ys):
    return max(np.linalg.norm(a - c) / max(np.linalg.norm(a), 1e-300) for a, c in zip(xs, ys))


# ------------------------------------------------------------------------------------------
# Test problems and sketch families
# ------------------------------------------------------------------------------------------
def problems(rng):
    out = []
    for (m, n, label) in [(40, 60, "under-determined 40x60"),
                          (60, 60, "square 60x60"),
                          (80, 50, "over-determined consistent 80x50")]:
        A = rng.standard_normal((m, n))
        b = A @ rng.standard_normal(n)                # consistent: b in range(A)
        out.append((label, A, b))
    # an ill-conditioned square problem: singular values from 1 to 1e-6
    n = 50
    U, _ = np.linalg.qr(rng.standard_normal((n, n)))
    V, _ = np.linalg.qr(rng.standard_normal((n, n)))
    A = U @ np.diag(np.logspace(0, -6, n)) @ V.T
    out.append(("square 50x50, cond 1e6", A, A @ rng.standard_normal(n)))
    return out


def sketch_families(A, rng):
    m, n = A.shape
    G = rng.standard_normal((m, m))
    perm = rng.permutation(m)
    cols = rng.permutation(n)
    return {
        "residual  s_k = r_{k-1}":   lambda k, x, r: r,
        "Gaussian  s_k = randn":     lambda k, x, r: G[:, k],
        "Kaczmarz  s_k = e_{i_k}":   lambda k, x, r: np.eye(m)[:, perm[k]],
        "columns   s_k = A e_{j_k}": lambda k, x, r: A[:, cols[k % n]],
    }


def weights(A):
    n = A.shape[1]
    d = 1.0 / (np.sum(A * A, axis=0) + 1.0)          # a diagonal weight as in PLSS_RW2
    return {"W = I": np.eye(n), "W = diag": np.diag(d)}


def main():
    rng = np.random.default_rng(SEED)
    worst = 0.0
    print("Part 1: scaled ABS (H_1 = W, v_i = s_i, z_i = w_i = A^T v_i)  vs  PLSS definition")
    print("        diff  = max over iterates of ||x_k^ABS - x_k^PLSS|| / ||x_k^PLSS||")
    print("        kappa = max_k cond of the sketched system;  ratio = diff / (eps * kappa)")
    print(f"  {'problem':34s} {'weight':9s} {'sketch':26s} {'k':>3s}  {'diff':>9s}  {'kappa':>9s}  {'ratio':>9s}")
    for label, A, b in problems(rng):
        m, n = A.shape
        rank = np.linalg.matrix_rank(A)
        for wname, W in weights(A).items():
            for sname, sk in sketch_families(A, rng).items():
                # Residual sketches reach r = 0 after rank(A) steps, so stop one step earlier
                # (the last step would divide 0 by 0).  The other sketches are used for
                # min(m, rank(A)) steps, the largest number with A^T S_k of full rank.
                steps = rank - 1 if sname.startswith("residual") else min(m, rank)
                if label.startswith("square 50x50"):
                    steps = min(steps, 25)           # ill-conditioned: stop before rounding dominates
                xa = abs_huang(A, b, W, sk, steps)
                xp, kappa = plss_definition(A, b, W, sk, steps)
                d = max_rel_diff(xa, xp)
                ratio = d / (EPS * kappa)
                worst = max(worst, ratio)
                print(f"  {label:34s} {wname:9s} {sname:26s} {steps:3d}  {d:9.2e}  {kappa:9.2e}"
                      f"  {ratio:9.2e}")

    # Minimum-norm property: with x_0 = 0 and W = I the final iterate is A^+ b.
    label, A, b = problems(np.random.default_rng(SEED))[0]
    xp, _ = plss_definition(A, b, np.eye(A.shape[1]), lambda k, x, r: r, np.linalg.matrix_rank(A))
    xplus = np.linalg.pinv(A) @ b
    mn = np.linalg.norm(xp[-1] - xplus) / np.linalg.norm(xplus)
    print(f"\n  minimum-norm check ({label}, residual sketch, {len(xp)} steps): "
          f"||x - A^+ b|| / ||A^+ b|| = {mn:.2e}")
    worst = max(worst, mn / EPS / 1e2)              # must be at rounding level

    # ------------------------------------------------------------------------------------
    # Part 1b: the short recursion (PLSS Algorithm 5.1) against the explicit Abaffian.
    # Same iterates in exact arithmetic; in floating point the recursion loses orthogonality
    # gradually (as CG and Craig do), the Abaffian does not.  Information only, no pass/fail.
    # ------------------------------------------------------------------------------------
    print("\nPart 1b: PLSS Algorithm 5.1 (short recursion) vs scaled ABS, residual sketch, W = I")
    print(f"  {'problem':34s} {'cond(A)':>8s}  {'k':>3s}  {'||x_ABS-x_Alg1||/||x||':>23s}"
          f"  {'relres ABS':>10s}  {'relres Alg1':>11s}")
    for label, A, b in problems(np.random.default_rng(SEED))[:3]:
        K = np.linalg.matrix_rank(A) - 1
        xa = abs_huang(A, b, np.eye(A.shape[1]), lambda k, x, r: r, K)
        x1 = plss_algorithm1(A, b, K)
        for k in sorted({K // 4, K // 2, 3 * K // 4, K}):
            d = np.linalg.norm(xa[k - 1] - x1[k - 1]) / np.linalg.norm(xa[k - 1])
            ra = np.linalg.norm(A @ xa[k - 1] - b) / np.linalg.norm(b)
            r1 = np.linalg.norm(A @ x1[k - 1] - b) / np.linalg.norm(b)
            print(f"  {label:34s} {np.linalg.cond(A):8.1e}  {k:3d}  {d:23.2e}  {ra:10.1e}  {r1:11.1e}")

    # ------------------------------------------------------------------------------------
    # Part 2: the authors' code, if a clone is given
    # ------------------------------------------------------------------------------------
    if len(sys.argv) > 1:
        path = os.path.join(sys.argv[1], "PYTHON")
        sys.path.insert(0, path)
        from plss_R import plss_R
        from plss_RW2 import plss_RW2
        from plss_KZ import plss_KZ
        print("\nPart 2: authors' PLSS code (" + path + ") vs scaled ABS")
        for label, A, b in problems(np.random.default_rng(SEED + 1))[:3]:
            m, n = A.shape
            K = np.linalg.matrix_rank(A) - 1
            x0 = np.zeros(n)
            if m <= n:                                 # reproduce PLSS_RW2's diagonal weight
                Wd = np.minimum(np.sqrt(np.sum(A * A, 0) + 1), 1e5)
            else:
                Wd = np.sqrt(np.sum(A * A, 0))
            runs = [
                ("plss_R   (residual, W = I)", lambda: plss_R(x0, A, b, tol=0.0, maxiter=K, store=1),
                 np.eye(n), lambda k, x, r: r),
                ("plss_RW2 (residual, W diag)", lambda: plss_RW2(x0, A, b, tol=0.0, maxiter=K, store=1),
                 np.diag(1.0 / Wd ** 2), lambda k, x, r: r),
                ("plss_KZ  (Kaczmarz, W = I)", lambda: plss_KZ(x0, A, b, tol=0.0, maxiter=K, store=1),
                 np.eye(n), lambda k, x, r: np.eye(m)[:, k]),
            ]
            for name, run, W, sk in runs:
                try:
                    xc, _, outs = run()
                except Exception as exc:               # report, do not hide, a failed run
                    print(f"  {label:34s} {name:28s} FAILED to run: {exc}")
                    worst = np.inf
                    continue
                xa = abs_huang(A, b, W, sk, K)
                res_abs = np.array([np.linalg.norm(A @ x - b) for x in xa])
                errs = np.array(outs["errs"])          # ||r|| of x_0, x_1, ... as stored by PLSS
                L = min(len(errs) - 1, len(res_abs))
                # the residual of a finite-termination method falls to rounding level at the
                # end, where relative differences only measure rounding: compare the first 3/4
                L3 = max(1, (3 * L) // 4)
                dres = np.max(np.abs(errs[1:L3 + 1] - res_abs[:L3]) / errs[1:L3 + 1])
                dx = np.linalg.norm(xc - xa[K - 1]) / np.linalg.norm(xc)
                worst = max(worst, max(dres, dx) / EPS / 1e2)
                print(f"  {label:34s} {name:28s} iters {L:3d}  residual-norm diff {dres:9.2e}"
                      f"  final x diff {dx:9.2e}")
    else:
        print("\n(Part 2 skipped: pass the path of a clone of github.com/johannesbrust/PLSS to run it)")

    print(f"\nworst ratio diff / (eps * kappa): {worst:.2e}   (pass if <= {C_TOL:.0e})")
    sys.exit(0 if worst <= C_TOL else 1)


if __name__ == "__main__":
    main()
