"""Arithmetic used by the generators: arbitrary precision, exact ranks, integer systems, file formats.

Why not simply numpy?  Two reasons.

* Reproducibility.  BLAS, LAPACK and the C library give slightly different last bits on different machines, so a
  matrix generated with them would not have the same checksum everywhere.  Here everything is computed with
  PREC bits (Arb) and rounded once, to the nearest double: the files are identical, bit by bit, on every machine.
* Trustworthy references.  Many matrices of the suite have a condition number above 1e16.  In double precision
  neither their condition number nor their solution can be computed.
"""
import hashlib
import math
from fractions import Fraction

import numpy as np
from flint import arb, arb_mat, ctx, fmpq, fmpz_mat, nmod_mat

PREC = 500                      # bits: enough for the square of a condition number of 1e60
ctx.prec = PREC
UNIT = 2.0 ** -53               # rounding unit of the double format
PRIME = 2 ** 61 - 1             # the ranks are computed modulo this prime, see pivots()


# ---- conversions ------------------------------------------------------------------------------------------------

def to_arb(v):
    """Exact conversion of an int, a double or a Fraction (Fractions are rounded to PREC bits)."""
    if isinstance(v, arb):
        return v
    if isinstance(v, Fraction):
        return arb(fmpq(v.numerator, v.denominator))
    if isinstance(v, (int, np.integer)):
        return arb(int(v))
    return arb(float(v))


def matrix(rows):
    """arb_mat from a list of rows, or from a two-dimensional numpy array."""
    return arb_mat([[to_arb(v) for v in row] for row in rows])


def column(values):
    return arb_mat([[to_arb(v)] for v in values])


def to_numpy(M):
    """Round to the nearest double."""
    return np.array([[float(v) for v in row] for row in M.tolist()], dtype=float).reshape(M.nrows(), M.ncols())


def middle(M):
    """Forget the error bounds: iterations would otherwise make them grow without reason."""
    return arb_mat([[v.mid() for v in row] for row in M.tolist()])


def select(M, rows, cols):
    t = M.tolist()
    return arb_mat([[t[i][j] for j in cols] for i in rows])


# ---- exact rank ---------------------------------------------------------------------------------------------------

def _residue(v):
    """A double is an integer divided by a power of two, so it has an exact image modulo PRIME."""
    f = v if isinstance(v, Fraction) else Fraction(v)
    return f.numerator % PRIME * pow(f.denominator, -1, PRIME) % PRIME


def pivots(A):
    """Indices (rows, columns) of a largest nonsingular submatrix of A, taken as an EXACT rational matrix.

    The elimination is done modulo a prime of 61 bits.  A rank modulo a prime never exceeds the true rank, and is
    smaller only if the prime divides certain minors: probability of the order of 1e-18 for each matrix.
    """
    t = [[_residue(v) for v in row] for row in (A.tolist() if isinstance(A, np.ndarray) else A)]

    def pivot_columns(rows):
        R, rank = nmod_mat(len(rows), len(rows[0]), [v for r in rows for v in r], PRIME).rref()
        found, j = [], 0
        for i in range(rank):
            while int(R[i, j]) == 0:
                j += 1
            found.append(j)
        return found

    cols = pivot_columns(t)
    rows = pivot_columns([list(c) for c in zip(*t)])
    return rows, cols


# ---- pseudoinverse, solutions, condition numbers -------------------------------------------------------------------

class Reference:
    """Pseudoinverse with PREC bits of a matrix of known rank.

    With I, J the rows and columns of a nonsingular submatrix of maximal order, A = F G where F = A[:, J] and
    G = A[I, J]^-1 A[I, :]; then A+ = G' (G G')^-1 (F' F)^-1 F'.  It covers every case: square, least squares,
    minimum norm, incomplete rank.
    """

    def __init__(self, A, rows, cols):
        m, n, r = A.nrows(), A.ncols(), len(rows)
        if m == n == r:
            self.pinv = A.inv()
            return
        F = select(A, range(m), cols)
        left = (F.transpose() * F).inv() * F.transpose() if r < m else F.inv()
        if r < n:
            G = select(A, rows, cols).inv() * select(A, rows, range(n))
            left = G.transpose() * (G * G.transpose()).inv() * left
        self.pinv = left

    def solve(self, b):
        """Least-squares solution of minimum norm, not yet rounded."""
        return self.pinv * b

    def norm(self):
        """Spectral norm of the pseudoinverse, that is 1 / (smallest nonzero singular value)."""
        return float(np.linalg.norm(to_numpy(self.pinv), 2))


# ---- integer systems ------------------------------------------------------------------------------------------------

def solve_integer(A, b):
    """All the integer solutions of A x = b, exactly.  A: list of rows, b: list, Python integers.

    Returns a dictionary with rank, basis (rows: a basis of the lattice {x integer: A x = 0}, reduced by LLL) and
    either x (a short integer solution) or certificate = y, rational, such that y'A is integer but y'b is not, which
    proves that no integer solution exists (Schrijver 1986, corollary 4.1a).  If the system has no real solutions
    either, y'A = 0 and y'b = 1.
    """
    m, n = len(A), len(A[0])
    # Hermite form of [A' | I]: U A' = H, with U unimodular, held by the last n columns.
    H = fmpz_mat([[A[i][j] for i in range(m)] + [int(k == j) for k in range(n)] for j in range(n)]).hnf()
    H = [[int(v) for v in row] for row in H.tolist()]
    r = sum(any(row[:m]) for row in H)
    basis = [row[m:] for row in H[r:]]
    if basis:
        basis = [[int(v) for v in row] for row in fmpz_mat(basis).lll().tolist()]
    # A x = b with x = U' z becomes H' z = b: a triangular system, one pivot at a time.
    where = [next(j for j in range(m) if H[k][j]) for k in range(r)]
    z = []
    for k in range(r):
        s = sum(z[l] * H[l][where[k]] for l in range(k))
        z.append((Fraction(b[where[k]]) - s) / H[k][where[k]])
    result = {"rank": r, "basis": basis, "x": None, "certificate": None}
    T = [[H[l][where[k]] for l in range(r)] for k in range(r)]              # lower triangular: T z = b[where]

    def row_of_inverse(e):                                                  # w with w'T = e'
        w = [Fraction(0)] * r
        for l in reversed(range(r)):
            w[l] = (Fraction(e[l]) - sum(w[k] * T[k][l] for k in range(l + 1, r))) / T[l][l]
        return w

    for i in range(m):                                                      # is the system solvable over the reals?
        gap = b[i] - sum(z[l] * H[l][i] for l in range(r))
        if gap:
            y = [Fraction(0)] * m
            for k, w in enumerate(row_of_inverse([H[l][i] for l in range(r)])):
                y[where[k]] -= w / gap
            y[i] += 1 / gap
            result["certificate"], result["real"] = y, False
            return result
    result["real"] = True
    for k in range(r):
        if z[k].denominator != 1:                                           # not an integer: here is the proof
            y = [Fraction(0)] * m
            for l, w in enumerate(row_of_inverse([int(l == k) for l in range(r)])):
                y[where[l]] = w
            result["certificate"] = y
            return result
    x = [int(sum(z[k] * H[k][m + j] for k in range(r))) for j in range(n)]
    # Shorten x with the basis (Babai's rounding, repeated until nothing changes).
    for _ in range(200):
        changed = False
        for v in basis:
            q = round(Fraction(sum(s * t for s, t in zip(x, v)), sum(t * t for t in v)))
            if q:
                x, changed = [s - q * t for s, t in zip(x, v)], True
        if not changed:
            break
    result["x"] = x
    return result


# ---- random numbers -------------------------------------------------------------------------------------------------

class Random:
    """SplitMix64 (Steele, Lea, Flood 2014): ten lines, so the sequence cannot change with the version of a library."""

    def __init__(self, seed):
        self.state = seed

    def bits(self):
        self.state = (self.state + 0x9E3779B97F4A7C15) % 2 ** 64
        z = self.state
        z = (z ^ z >> 30) * 0xBF58476D1CE4E5B9 % 2 ** 64
        z = (z ^ z >> 27) * 0x94D049BB133111EB % 2 ** 64
        return z ^ z >> 31

    def integer(self, lo, hi):
        """Uniform in lo..hi (the bias, below 2^-50, does not matter here)."""
        return lo + self.bits() % (hi - lo + 1)

    def normal(self):
        """Box-Muller, with PREC bits."""
        u, v = arb(self.bits() + 1) / 2 ** 64, arb(self.bits()) / 2 ** 64
        return (-2 * u.log()).sqrt() * (2 * arb.pi() * v).cos()


# ---- files -----------------------------------------------------------------------------------------------------------

def _text(v):
    return str(int(v)) if isinstance(v, (int, np.integer)) else repr(float(v))     # repr reads back exactly


def write_matrix(path, A, comment):
    """Matrix Market, general.  Dense ("array") if more than half of the entries are nonzero, else "coordinate"."""
    integer = A.dtype == object or np.issubdtype(A.dtype, np.integer)
    kind, (m, n) = "integer" if integer else "real", A.shape
    nonzero = [(i, j) for j in range(n) for i in range(m) if A[i, j] != 0]
    dense = 2 * len(nonzero) > m * n
    with open(path, "w", newline="\n") as f:
        f.write(f"%%MatrixMarket matrix {'array' if dense else 'coordinate'} {kind} general\n% {comment}\n")
        if dense:
            f.write(f"{m} {n}\n")
            f.writelines(_text(A[i, j]) + "\n" for j in range(n) for i in range(m))
        else:
            f.write(f"{m} {n} {len(nonzero)}\n")
            f.writelines(f"{i + 1} {j + 1} {_text(A[i, j])}\n" for i, j in nonzero)
    return len(nonzero)


def write_vector(path, v):
    """One number per line, no header."""
    with open(path, "w", newline="\n") as f:
        f.writelines(_text(t) + "\n" for t in v)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def significant(v, digits=6):
    """A number for the manifest: few digits, so that it does not depend on the machine."""
    return None if v is None or not math.isfinite(v) else float(f"{v:.{digits}g}")
