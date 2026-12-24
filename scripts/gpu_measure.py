"""Measures that decide whether the ABS library should use an NVIDIA GPU (core issue 41, phase 1 of the plan).

It does not touch the library.  In an empty virtual environment:

    pip install "cupy-cuda13x[ctk]" abspack        (about 2 GB; the CUDA libraries come from PyPI)
    python gpu_measure.py --out results.json

    python gpu_measure.py --cpu --sizes 1000       (no GPU: checks the program itself)

What it measures:
  1. the card, its memory and the driver;
  2. copies between the memory of the computer and that of the card;
  3. the two matrix products of the blocked implicit LX, in their real shapes (one side is only `block` long), in
     single, double, and double emulated by cuBLAS (CUBLAS_EMULATE_DOUBLE_PRECISION=1, in a separate process
     because cuBLAS reads the variable when it starts);
  4. a complete PROTOTYPE of the implicit LX, with the products on the card and the choice of the pivots on the CPU;
  5. on the same matrices: the CPU library (abspack), LAPACK (numpy) and the LU of cuSOLVER (cupy).
Every time is the median of a few repetitions, after one that is not counted.
"""
import argparse, json, os, platform, statistics, subprocess, sys, time

import numpy as np

INNER = 32   # equations of the inner blocks of the panel


def median_time(run, repetitions, wait=lambda: None):
    """Median time of run(), in seconds.  wait() returns when the card has finished its work."""
    times = []
    for k in range(repetitions + 1):
        wait()
        t = time.perf_counter()
        run()
        wait()
        if k:                       # the first one also loads libraries and allocates memory
            times.append(time.perf_counter() - t)
    return statistics.median(times)


class LX:
    """Implicit LX for a square nonsingular A x = b, as cpp/src/kernels.cpp but with TWO levels of blocks.

    W (the transposed compact Abaffian) lives on the card; A stays in the memory of the computer.  For each panel only
    its rows go to the card, and only S = (panel) z_q comes back.  The pivots are chosen on the CPU, in groups of INNER
    equations.  It has no test of dependence and no waiting equations: random matrices do not need them.

    When a pivot is chosen its column of W is overwritten by the direction p_t of the ABS method, so that
    solve() can treat other right-hand sides (needed by the refinement) in O(n^2) operations.
    """

    def __init__(self, xp, A, dtype, block):
        n = A.shape[0]
        self.xp, self.A, self.n, self.dtype = xp, A, n, dtype
        self.to_cpu = (lambda a: a) if xp is np else xp.asnumpy
        self.time = {"gather": 0.0, "panel": 0.0}
        W = xp.zeros((n, n), dtype, order="F")
        order, self.blocks = np.arange(n), []
        for r0 in range(0, n, block):
            nb = min(block, n - r0)
            t = time.perf_counter()
            rows = A[r0:r0 + nb][:, order].astype(dtype, order="F")
            self.time["gather"] += time.perf_counter() - t
            S = xp.asarray(rows[:, r0:], order="F")
            if r0:                                                    # first product
                S = S + xp.asarray(rows[:, :r0], order="F") @ W[:r0, r0:]
            S = np.array(self.to_cpu(S), order="F")
            t = time.perf_counter()
            perm, F, L = self.panel(S)
            self.time["panel"] += time.perf_counter() - t
            order[r0:] = order[r0:][perm]
            # The columns that change place: only those, not the whole of W.
            moved = np.flatnonzero(perm != np.arange(n - r0))
            if r0 and moved.size:
                W[:r0, xp.asarray(r0 + moved)] = W[:r0, xp.asarray(r0 + perm[moved])]
            G = xp.asarray(F, order="F")
            P = xp.asarray(np.eye(nb, dtype=dtype) - np.triu(F[:, :nb], 1), order="F")
            if r0:                                                    # second product
                W[:r0, r0 + nb:] -= W[:r0, r0:r0 + nb] @ G[:, nb:]
                W[:r0, r0:r0 + nb] = W[:r0, r0:r0 + nb] @ P
            W[r0:r0 + nb, r0:r0 + nb] = P
            W[r0:r0 + nb, r0 + nb:] = -G[:, nb:]
            self.blocks.append((r0, nb, np.linalg.inv(L.astype(np.float64))))
        self.W, self.order = W, order

    def panel(self, S):
        """The ABS steps for the nb equations whose vectors s are the rows of S.

        Returns the permutation of the columns (pivots first), F (every null vector z_q becomes
        z_q - sum_l F(l,q) z_{pivot l}) and L, the products a_j^T p_t inside the panel, lower triangular.
        """
        nb, na = S.shape
        F, L = np.zeros((nb, na), S.dtype, order="F"), np.zeros((nb, nb), S.dtype)
        perm = np.arange(na)
        for i0 in range(0, nb, INNER):
            ib = min(INNER, nb - i0)
            # The true s of these equations after the steps of the previous inner blocks: one matrix product.
            T = S[i0:i0 + ib].copy(order="C")
            if i0:
                T -= T[:, :i0] @ F[:i0]
            f = np.zeros((ib, na), S.dtype)                           # steps of this inner block, by rows
            for e in range(ib):
                s = T[e] - T[e, i0:i0 + e] @ f[:e] if e else T[e].copy()
                t = i0 + e
                k = t + int(np.argmax(np.abs(s[t:])))
                if k != t:
                    for M in (S, F, T, f):
                        M[:, [t, k]] = M[:, [k, t]]
                    s[[t, k]], perm[[t, k]] = s[[k, t]], perm[[k, t]]
                row = s / s[t]
                row[:t + 1] = 0
                if e:
                    f[:e] -= np.outer(f[:e, t], row)
                f[e] = row
                f[e, t] = 0
            # The columns that became pivots keep in f the steps made BEFORE they were chosen.
            if i0:
                X = f.copy()
                X[:, :i0] = 0
                F[:i0] -= F[:i0, i0:i0 + ib] @ X
            F[i0:i0 + ib] = f
        P = np.eye(nb, dtype=S.dtype) - np.triu(F[:, :nb], 1)
        # S is still that of the beginning of the panel: S(j,:) times the direction p_t gives a_j^T p_t.
        L[:] = np.tril(S[:, :nb] @ P)
        return perm, F, L

    def keep_rows(self):
        """Copies A, with its columns in the order of the pivots, to the card (for solve)."""
        self.rows = self.xp.asarray(self.A[:, self.order].astype(self.dtype, order="C"))

    def solve(self, b):
        """The ABS steps x <- x - p_t (a_t^T x - b_t) / (a_t^T p_t), a block at a time."""
        xp = self.xp
        x, b = xp.zeros(self.n, self.dtype), xp.asarray(b.astype(self.dtype))
        for r0, nb, Linv in self.blocks:
            r = b[r0:r0 + nb] - (self.rows[r0:r0 + nb, :r0] @ x[:r0] if r0 else 0)
            y = xp.asarray(Linv.astype(self.dtype)) @ r
            x[:r0 + nb] += self.W[:r0 + nb, r0:r0 + nb] @ y
        out = np.empty(self.n)
        out[self.order] = self.to_cpu(x)
        return out


def solve_lx(xp, A, b, dtype, block):
    """Factors in dtype, then corrections with the residual in double.  Returns x, number of corrections, times."""
    f = LX(xp, A, dtype, block)
    f.keep_rows()
    x, last = f.solve(b), np.inf
    for step in range(1, 21):
        d = f.solve(b - A @ x)
        size = np.linalg.norm(d) / np.linalg.norm(x)
        if not size < last / 2:                                        # no more progress: rounding level (or failure)
            break
        x, last = x + d, size
        if size < 1e-15:
            break
    return x, step, f.time


def backward_error(A, b, x):
    return float(np.linalg.norm(b - A @ x) / (np.linalg.norm(A) * np.linalg.norm(x)))


def products(xp, wait, n, blocks, dtypes, repetitions):
    """Speed of the two products of the LX half way through (r0 = n/2 pivots), in GFLOPS."""
    out, h = [], n // 2
    for dtype in dtypes:
        r = xp.random.RandomState(1)
        W = xp.asarray(r.standard_normal((h, h)), dtype, order="F")
        for k in blocks:
            thin, tall = (xp.asarray(r.standard_normal(s), dtype, order="F") for s in ((k, h), (h, k)))
            flops = 2.0 * h * h * k
            out.append(dict(n=n, block=k, dtype=dtype,
                            first=flops / 1e9 / median_time(lambda: thin @ W, repetitions, wait),
                            second=flops / 1e9 / median_time(lambda: tall @ thin, repetitions, wait)))
            print(out[-1], flush=True)
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--sizes", type=int, nargs="+", default=[2000, 4000, 8000, 12000])
    p.add_argument("--blocks", type=int, nargs="+", default=[32, 128, 256, 512])
    p.add_argument("--panel-blocks", type=int, nargs="+", default=[128, 256, 512], help="blocks of the LX prototype")
    p.add_argument("--repetitions", type=int, default=3)
    p.add_argument("--no-emulated", action="store_true", help="skip the second run with emulated double precision")
    p.add_argument("--cpu", action="store_true", help="no GPU: check of the program")
    p.add_argument("--emulated-part", action="store_true", help=argparse.SUPPRESS)
    p.add_argument("--out", default="results.json")
    a = p.parse_args()
    if a.cpu:
        xp, wait, res = np, (lambda: None), {}
    else:
        import cupy as xp
        wait = xp.cuda.get_current_stream().synchronize
        g = xp.cuda.runtime.getDeviceProperties(0)
        free, total = xp.cuda.runtime.memGetInfo()
        res = dict(card=g["name"].decode(), capability=f'{g["major"]}.{g["minor"]}', memory=total, free=free,
                   driver=xp.cuda.runtime.driverGetVersion(), cuda=xp.cuda.runtime.runtimeGetVersion(),
                   cards=xp.cuda.runtime.getDeviceCount())             # only the first one is measured
    cpu = platform.processor()
    if os.path.exists("/proc/cpuinfo"):                                  # on Linux processor() says only x86_64
        with open("/proc/cpuinfo") as f:
            cpu = next((line.split(":", 1)[1].strip() for line in f if line.startswith("model name")), cpu)
    res.update(system=platform.platform(), cpu=cpu, cores=os.cpu_count(), numpy=np.__version__)
    print(res, flush=True)

    # In the process with the emulated double precision only what uses double products on the card is repeated.
    doubles = ["float64"] if a.emulated_part else ["float32", "float64"]
    res["products"] = products(xp, wait, min(8000, max(a.sizes)), a.blocks, doubles, a.repetitions)
    if not a.cpu and not a.emulated_part:
        h = np.ones(2 ** 25)                                            # 268 MB
        c = xp.asarray(h)
        res["copy_GB_s"] = dict(to_card=h.nbytes / 1e9 / median_time(lambda: xp.asarray(h), 5, wait),
                                from_card=h.nbytes / 1e9 / median_time(lambda: xp.asnumpy(c), 5, wait))
        print(res["copy_GB_s"], flush=True)
        del c

    res["systems"] = []
    for n in a.sizes:
        r = np.random.default_rng(n)
        A, b = r.standard_normal((n, n)), r.standard_normal(n)

        def record(name, run, **more):
            """Times run(), which returns x or (x, corrections, times of the parts)."""
            try:
                last = []
                t = median_time(lambda: last.__setitem__(slice(None), [run()]), a.repetitions, wait)
            except Exception as e:                                       # for example not enough memory on the card
                row = dict(n=n, method=name, error=f"{type(e).__name__}: {e}"[:200], **more)
            else:
                x, steps, parts = last[0] if isinstance(last[0], tuple) else (last[0], None, None)
                row = dict(n=n, method=name, seconds=t, backward_error=backward_error(A, b, x), corrections=steps,
                           parts=parts, **more)
            res["systems"].append(row)
            print(row, flush=True)
            if xp is not np:
                xp.get_default_memory_pool().free_all_blocks()

        for dtype in doubles:
            for k in a.panel_blocks:
                record("LX prototype", lambda: solve_lx(xp, A, b, dtype, k), dtype=dtype, block=k)
        if xp is not np:
            for dtype in doubles:
                record("cuSOLVER LU", lambda: xp.asnumpy(xp.linalg.solve(xp.asarray(A, dtype), xp.asarray(b, dtype))), dtype=dtype)
        if not a.emulated_part:
            record("LAPACK LU (CPU)", lambda: np.linalg.solve(A, b), dtype="float64")
            try:
                import abspack
            except ImportError:
                res["abspack"] = "not installed"
            else:
                res["abspack"] = getattr(abspack, "__version__", "?")
                F = np.asfortranarray(A)
                record("abspack (CPU)", lambda: np.asarray(abspack.solve(F, b).x), dtype="float64")
        with open(a.out, "w") as f:                                      # saved after each size
            json.dump(res, f, indent=1)

    if not a.cpu and not a.emulated_part and not a.no_emulated:
        part = a.out + ".emulated"
        subprocess.run([sys.executable, __file__, "--emulated-part", "--out", part, "--repetitions", str(a.repetitions),
                        "--sizes", *map(str, a.sizes), "--blocks", *map(str, a.blocks),
                        "--panel-blocks", *map(str, a.panel_blocks)],
                       env={**os.environ, "CUBLAS_EMULATE_DOUBLE_PRECISION": "1"}, check=False)
        if os.path.exists(part):
            with open(part) as f:
                res["emulated"] = json.load(f)
            os.remove(part)
            with open(a.out, "w") as f:
                json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
