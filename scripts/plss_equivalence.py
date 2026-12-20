"""
Numerical check: PLSS with residual sketches (Brust & Saunders, SIAM J. Sci. Comput. 45, 2023,
arXiv:2207.07615) produces the same iterates as the scaled ABS Huang method with v_i = r_i.

Why it matters: PLSS is a 2023 "sketch-and-project" solver from Stanford that does not cite the
ABS literature, yet it is a member of the scaled ABS class (Abaffy-Spedicato 1989/1990):
  * scaled Huang:  H_1 = I, z_i = w_i = A^T v_i  ->  x_{i+1} is the minimum-norm correction of
    x_1 that satisfies the scaled equations V_i^T A x = V_i^T b;
  * PLSS (residual sketch): S_k = [r_0, ..., r_k], x_{k+1} = argmin ||x - x_0||
    subject to S_k^T A x = S_k^T b.
With v_i = r_i the two definitions coincide; this script checks it iterate by iterate.

Run:  python3 scripts/plss_equivalence.py     (needs numpy only)
"""
import numpy as np

rng = np.random.default_rng(1)
m, n = 40, 60                      # underdetermined consistent system
A = rng.standard_normal((m, n))
b = A @ rng.standard_normal(n)

# --- scaled ABS, Huang parameters, v_i = current residual (dense Abaffian, textbook form) ---
H = np.eye(n)                      # Abaffian H_1 = I
x = np.zeros(n)                    # x_1 = 0
abs_iterates = []
for i in range(m):
    v = A @ x - b                  # v_i = r_i (residual convention of the ABS papers: A x - b)
    s = H @ (A.T @ v)              # s_i = H_i A^T v_i
    z = A.T @ v                    # Huang: z_i = w_i = A^T v_i
    p = H.T @ z                    # search direction p_i = H_i^T z_i
    x = x - (v @ (A @ x - b)) / (v @ (A @ p)) * p      # step along p_i
    H = H - np.outer(s, H.T @ z) / (z @ s)             # rank-one update of the Abaffian
    abs_iterates.append(x.copy())

# --- PLSS with residual sketches, written directly from its definition ---
y = np.zeros(n)
sketch = []
worst = 0.0
for i in range(m):
    sketch.append(b - A @ y)                         # append the current residual to the sketch
    S = np.array(sketch).T
    y = np.linalg.pinv(S.T @ A) @ (S.T @ b)          # minimum-norm point of the sketched system
    worst = max(worst, np.linalg.norm(y - abs_iterates[i]) / np.linalg.norm(y))

print("max relative difference ABS(v=r) vs PLSS iterates:", worst)
print("final residual:", np.linalg.norm(A @ x - b))
print("distance from minimum-norm solution:", np.linalg.norm(x - np.linalg.pinv(A) @ b))
