# Random matrices, one thread

| Problem | m x n | Method | Seconds | LAPACK | Ratio | Range of the ratio | Runs |
|---|---|---|---|---|---|---|---|
| random | 500 x 500 | `dsolve` | 0.00389 | 0.00325 | 1.21 | 1.20 - 1.71 | 5 |
| random | 500 x 500 | `dminnorm` | 0.0178 | 0.00325 | 5.64 | 5.46 - 6.60 | 5 |
| random | 1000 x 500 | `dlstsq` | 0.0321 | 0.0153 | 2.13 | 2.03 - 2.34 | 5 |
| random | 1000 x 1000 | `dsolve` | 0.0272 | 0.0193 | 1.43 | 1.37 - 1.48 | 5 |
| random | 1000 x 1000 | `dminnorm` | 0.127 | 0.0193 | 6.24 | 5.98 - 6.85 | 5 |
| random | 2000 x 1000 | `dlstsq` | 0.224 | 0.0947 | 2.36 | 2.28 - 2.39 | 5 |
| random | 2000 x 2000 | `dsolve` | 0.227 | 0.154 | 1.44 | 1.37 - 1.48 | 5 |
| random | 2000 x 2000 | `dminnorm` | 1.05 | 0.154 | 6.77 | 6.49 - 7.58 | 5 |
| random | 4000 x 2000 | `dlstsq` | 1.94 | 0.807 | 2.47 | 2.44 - 2.48 | 5 |
| random | 3000 x 3000 | `dsolve` | 0.59 | 0.4 | 1.46 | 1.45 - 1.48 | 3 |
| random | 3000 x 3000 | `dminnorm` | 3.32 | 0.4 | 8.03 | 8.03 - 8.39 | 3 |
| random | 6000 x 3000 | `dlstsq` | 7.42 | 2.99 | 2.46 | 2.43 - 2.47 | 3 |

# Random matrices, four threads

| Problem | m x n | Method | Seconds | LAPACK | Ratio | Range of the ratio | Runs |
|---|---|---|---|---|---|---|---|
| random | 500 x 500 | `dsolve` | 0.0041 | 0.00322 | 1.29 | 1.23 - 1.49 | 5 |
| random | 500 x 500 | `dminnorm` | 0.0128 | 0.00322 | 3.88 | 3.44 - 4.26 | 5 |
| random | 1000 x 500 | `dlstsq` | 0.0229 | 0.0134 | 1.63 | 1.50 - 1.73 | 5 |
| random | 1000 x 1000 | `dsolve` | 0.0244 | 0.0208 | 1.13 | 1.11 - 1.19 | 5 |
| random | 1000 x 1000 | `dminnorm` | 0.0866 | 0.0208 | 3.45 | 3.18 - 3.83 | 5 |
| random | 2000 x 1000 | `dlstsq` | 0.126 | 0.0598 | 2.19 | 2.14 - 2.36 | 5 |
| random | 2000 x 2000 | `dsolve` | 0.133 | 0.15 | 0.89 | 0.81 - 0.91 | 5 |
| random | 2000 x 2000 | `dminnorm` | 0.445 | 0.15 | 2.92 | 2.74 - 3.34 | 5 |
| random | 4000 x 2000 | `dlstsq` | 0.733 | 0.3 | 2.48 | 2.43 - 2.61 | 5 |
| random | 3000 x 3000 | `dsolve` | 0.376 | 0.458 | 0.79 | 0.77 - 0.87 | 3 |
| random | 3000 x 3000 | `dminnorm` | 1.32 | 0.458 | 2.83 | 2.74 - 2.86 | 3 |
| random | 6000 x 3000 | `dlstsq` | 2.32 | 0.918 | 2.53 | 2.52 - 2.54 | 3 |
