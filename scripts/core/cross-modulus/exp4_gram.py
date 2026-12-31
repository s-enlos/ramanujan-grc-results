"""Experiment 4 (evidence only). The Gram matrix of the Halasz-Montgomery argument.
phi_m = (K_q^+(m))_{q in (Q,2Q]} in R^K,  G_S(m,m') = <phi_m, phi_m'> = Delta(m,m').
Halasz: |S| V^2 <= |xi|^2 * lambda_max(G_S) if |b(m)| >= V on S, b = <xi, phi_m>.
If the phi_m behaved like independent random vectors with E K^2 = v:  lambda_max ~ v (sqrt K + sqrt|S|)^2.
Also: off-diagonal entries Delta(m,m')/ (v sqrt K) should be ~ N(0,1).
Usage: python -I exp4_gram.py RANK Q N
"""
import sys, math
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from klcommon import *
rank = int(sys.argv[1]); Q = int(sys.argv[2]); N = int(sys.argv[3])
qs = primes_between(Q, 2 * Q); K = len(qs)
tabs = [kplus_table(q, rank) for q in qs]
v = float(np.mean([np.mean(T ** 2) for T in tabs]))
print(f"rank {rank}, Q={Q}, K={K}, v = mean K^2 = {v:.3f}")
def Phi(ms):
    ms = [int(m) for m in ms]
    return np.array([[T[m % q] for q, T in zip(qs, tabs)] for m in ms])
def report(name, ms):
    ms = [m for m in ms if all(m % q for q in qs)]
    F = Phi(ms); R = len(ms)
    G = F @ F.T
    lam = np.linalg.eigvalsh(G)[-1]
    off = G[~np.eye(R, dtype=bool)] / (v * math.sqrt(K))
    mp = v * (math.sqrt(K) + math.sqrt(R)) ** 2
    ones = F.sum(axis=1) / math.sqrt(v * K)            # b(m) with flat weights, in s.d. units
    print(f"  {name:<34s} |S|={R:<5d} lam_max={lam:9.1f}  MP edge={mp:9.1f}  ratio={lam/mp:5.2f} | off-diag: mean^2={np.mean(off**2):.3f} mean^4={np.mean(off**4):.2f} max={np.abs(off).max():.2f} (Gauss max ~{math.sqrt(2*math.log(R*R/2)):.2f}) | flat b: mean={ones.mean():+.2f} max|b|={np.abs(ones).max():.2f}")
def dcount(n):
    c = 0
    for d in range(1, int(n ** 0.5) + 1):
        if n % d == 0:
            c += 1 if d * d == n else 2
    return c
M = Q ** 3
rng = np.random.default_rng(7)
report("initial segment [1,N]", range(1, N + 1))
report("(Q^3, Q^3+N]", range(M + 1, M + N + 1))
report("random m < 10^12", rng.integers(1, 10 ** 12, N))
pr = [p for p in range(M, M + 40 * N) if all(p % d for d in range(2, int(p ** 0.5) + 1))][:N]
report("primes above Q^3", pr)
report("squares t^2, t<=N", [t * t for t in range(1, N + 1)])
report("%d-th powers t^n" % rank, [t ** rank for t in range(1, N + 1)])
top = sorted(range(1, 200001), key=lambda n: -dcount(n))[:N]
report("most divisors, n<=2*10^5", top)
report("multiples of 5040", [5040 * t for t in range(1, N + 1)])
report("geometric 2^i 3^j", sorted([2 ** i * 3 ** j for i in range(60) for j in range(40)])[:N])
