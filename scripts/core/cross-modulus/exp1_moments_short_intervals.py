"""Experiment 1 (evidence only). Moments of b(m) = sum_{q in (Q,2Q]} K_q^+(c m) on SHORT intervals.

For each interval I = (M, 2M], M = Q^tau, and each multiplier c:
  ratio_{2t} = (1/|I|) sum_{m in I} b(cm)^{2t}  /  E_indep[S^{2t}]
where E_indep is the exact full-period (CRT) average.  Completion proves ratio ~ 1 only for |I| >= Q^{2t}.
Also the 'distinct primes' part: D_k(I) = sum_{m in I} e_k(K_q(cm)), compared with
  indep = sqrt(|I| e_k(var_q))           (what independence of the tuples predicts, r.m.s.)
  need  = |I| K^{k/2}                    (what a Gaussian moment of order k needs)
  compl = C(K,k) * Q^{k/2}               (what completion gives, tuple by tuple)
Usage: python -I exp1_moments_short_intervals.py RANK Q
"""
import sys, math, random
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from klcommon import *

rank = int(sys.argv[1]) if len(sys.argv) > 1 else 3
Q = int(sys.argv[2]) if len(sys.argv) > 2 else 128
qs = primes_between(Q, 2 * Q)
K = len(qs)
tabs = [kplus_table(q, rank) for q in qs]
if rank == 3:
    q0 = qs[0]
    assert abs(kl_table(q0, 3)[5] - brute_kl3(q0, 5)) < 1e-9
print(f"rank {rank}, Q={Q}, K={K} primes {qs[0]}..{qs[-1]}, trivial sup {2*rank*K}, sqrt(2K)={math.sqrt(2*K):.2f}")
TMAX = 7
mom = independent_moments(tabs, 2 * TMAX)
var = [float(np.mean(T ** 2) - np.mean(T) ** 2) for T in tabs]
print("independent (full period) moments E S^{2t}, t=1..7:", ["%.4g" % mom[2 * t] for t in range(1, TMAX + 1)])
print("Gaussian (2t-1)!! (2K)^t                         :",
      ["%.4g" % (math.prod(range(1, 2 * t, 2)) * (sum(var)) ** t) for t in range(1, TMAX + 1)])

KMAX = 8
ev = elem_sym_of(var, KMAX)
print("\n-- dyadic intervals (M,2M], M=Q^tau --")
print("tau  c        |I|      " + " ".join(f"r{2*t:<6d}" for t in range(1, TMAX + 1)) + "  max|b|")
rows = []
for tau in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5]:
    M = int(round(Q ** tau))
    if M > 3e7:
        continue
    for c in [1, 2, 3, 7, 1009, 10 ** 6 + 3]:
        b = b_values(tabs, qs, M, M, c)
        r = [float(np.mean(b ** (2 * t))) / mom[2 * t] for t in range(1, TMAX + 1)]
        print(f"{tau:<4} {c:<8d} {M:<8d} " + " ".join(f"{x:<7.3f}" for x in r) + f"  {np.abs(b).max():.2f}")
        if c in (1, 1009):
            D = elem_sym_sums(tabs, qs, M, M, KMAX, c)
            rows.append((tau, c, M, D))
print("\n-- distinct-prime sums D_k(I) = sum_{m in I} e_k(K_q(cm)) --")
print("tau  c     k  D_k           D_k/indep   D_k/need    compl/need")
for tau, c, M, D in rows:
    for k in (2, 4, 6, 8):
        indep = math.sqrt(M * ev[k])
        need = M * K ** (k / 2)
        compl = math.comb(K, k) * Q ** (k / 2)
        print(f"{tau:<4} {c:<5d} {k}  {D[k]:<13.4g} {D[k]/indep:<11.3f} {D[k]/need:<11.3g} {compl/need:<10.3g}")

print("\n-- worst of 300 intervals at random positions (uniform mod prod q), random multiplier coprime to all q --")
random.seed(1)
P = math.prod(qs)
for tau in [1.0, 1.5, 2.0, 2.5]:
    M = int(round(Q ** tau))
    worst = [0.0] * TMAX
    best = [9e9] * TMAX
    for _ in range(300):
        s = random.randrange(P)
        c = random.randrange(1, P)
        while math.gcd(c, P) > 1:
            c = random.randrange(1, P)
        b = b_values(tabs, qs, s, M, c)
        for t in range(1, TMAX + 1):
            x = float(np.mean(b ** (2 * t))) / mom[2 * t]
            worst[t - 1] = max(worst[t - 1], x)
            best[t - 1] = min(best[t - 1], x)
    print(f"tau={tau} |I|={M}: max ratio " + " ".join(f"{x:.3g}" for x in worst))
    print(f"                min ratio " + " ".join(f"{x:.3g}" for x in best))
