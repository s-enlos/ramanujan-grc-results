"""Experiment 2 (evidence only). Horizontal sums at FIXED small arguments:
B(a) = (sum_q var_q)^{-1/2} * sum_{q in (Q,2Q]} K_q^+(a),  a = 1..A.
Under horizontal independence B(a) is approximately N(0,1) for each a.
Looks for structure (squares, cubes, small a) among the largest |B(a)|.
Usage: python -I exp2_small_arguments.py RANK Q A
"""
import sys, math
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from klcommon import *
rank = int(sys.argv[1]); Q = int(sys.argv[2]); A = int(sys.argv[3])
qs = primes_between(Q, 2 * Q); K = len(qs)
tabs = [kplus_table(q, rank) for q in qs]
sd = math.sqrt(sum(float(np.mean(T ** 2)) for T in tabs))
a = np.arange(1, A + 1)
B = sum(T[a % q] for q, T in zip(qs, tabs)) / sd
print(f"rank {rank} Q={Q} K={K}  a<=A={A}:  mean B = {B.mean():.4f}, mean B^2 = {np.mean(B**2):.4f}, mean B^4 = {np.mean(B**4):.3f} (Gaussian 3), max|B| = {np.abs(B).max():.2f}, sqrt(2 log A) = {math.sqrt(2*math.log(A)):.2f}")
top = np.argsort(-np.abs(B))[:12]
print("largest |B(a)|:", [(int(a[i]), round(float(B[i]), 2)) for i in top])
def stat(name, idx):
    idx = [i for i in idx if 1 <= i <= A]
    v = B[np.array(idx) - 1]
    print(f"  {name:<22s} n={len(idx):<5d} mean B = {v.mean():+.3f} (sd of mean {1/math.sqrt(len(idx)):.3f}), mean B^2 = {np.mean(v**2):.3f}")
stat("a <= 30", range(1, 31))
stat("a <= Q/4", range(1, Q // 4 + 1))
stat("squares", [t * t for t in range(1, int(A ** 0.5) + 1)])
stat("cubes", [t ** 3 for t in range(1, int(round(A ** (1 / 3))) + 2)])
stat("n-th powers" if rank != 3 else "(cubes again)", [t ** rank for t in range(1, 40)])
stat("2*squares", [2 * t * t for t in range(1, int((A / 2) ** 0.5) + 1)])
stat("primes", [p for p in range(2, A + 1) if all(p % d for d in range(2, int(p ** 0.5) + 1))])
# correlation between a and neighbours / multiples (horizontal Gram entries)
for lam in (2, 3, 4, 8, 27):
    n = A // lam
    c = float(np.mean(B[:n] * B[lam * np.arange(1, n + 1) - 1]))
    print(f"  mean of B(a)B({lam}a), a<={n}: {c:+.4f}  (sd {1/math.sqrt(n):.4f})")
c = float(np.mean(B[:-1] * B[1:])); print(f"  mean of B(a)B(a+1): {c:+.4f} (sd {1/math.sqrt(A):.4f})")
