"""Experiment 3 (evidence only). The horizontal bias seen in Experiment 2 is the 'integer point' term.

For rank 3:  Kl_3(a;q) = sum_{xyz = a mod q} e((x+y+z)/q).  The integer solutions xyz = a (in Z) with
|x|,|y|,|z| < q/2 are solutions for EVERY q, with phase e((x+y+z)/q) close to 1 when x+y+z << q.
Lattice term:  Lat_q(a) = (2/q) * sum_{xyz=a in Z, |x|,|y|,|z|<q/2} cos(2 pi (x+y+z)/q).
Compare sum_q K_q^+(a) with sum_q Lat_q(a), and look at the residual.
Usage: python -I exp3_lattice_term.py Q A
"""
import sys, math
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from klcommon import *
Q = int(sys.argv[1]); A = int(sys.argv[2])
qs = primes_between(Q, 2 * Q); K = len(qs)
tabs = [kplus_table(q, 3) for q in qs]
sd = math.sqrt(sum(float(np.mean(T ** 2)) for T in tabs))
qarr = np.array(qs, dtype=float)

def divisors(n):
    ds = [d for d in range(1, int(n ** 0.5) + 1) if n % d == 0]
    return sorted(set(ds + [n // d for d in ds]))

def lattice(a):
    """vector over q of Lat_q(a)"""
    tot = np.zeros(K)
    ds = divisors(a)
    for x in ds:
        for y in divisors(a // x):
            z = a // (x * y)
            for sx, sy, sz in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)):
                s = sx * x + sy * y + sz * z
                ok = (qarr / 2 > max(x, y, z))
                tot += ok * np.cos(2 * np.pi * s / qarr)
    return 2 * tot / qarr

a = np.arange(1, A + 1)
S = sum(T[a % q] for q, T in zip(qs, tabs))          # sum_q K_q(a)
Lat = np.array([lattice(int(x)).sum() for x in a])
R = S - Lat
print(f"rank 3, Q={Q}, K={K}, a<={A}; sd of sum_q K_q = {sd:.2f}")
print(f"raw      : mean (S/sd)^2 = {np.mean((S/sd)**2):.4f}, mean^4 = {np.mean((S/sd)**4):.3f}, max |S|/sd = {np.abs(S/sd).max():.2f}")
print(f"residual : mean (R/sd)^2 = {np.mean((R/sd)**2):.4f}, mean^4 = {np.mean((R/sd)**4):.3f}, max |R|/sd = {np.abs(R/sd).max():.2f}   (sqrt(2 log A) = {math.sqrt(2*math.log(A)):.2f})")
print(f"correlation of S with Lat: {np.corrcoef(S, Lat)[0,1]:.3f};  regression slope of S on Lat: {np.sum(S*Lat)/np.sum(Lat*Lat):.3f}")
top = np.argsort(-np.abs(S))[:8]
print("a, S/sd, Lat/sd, R/sd at the largest |S|:")
for i in top:
    print(f"   a={int(a[i]):<7d} {S[i]/sd:+7.2f} {Lat[i]/sd:+7.2f} {R[i]/sd:+7.2f}")
top = np.argsort(-np.abs(R))[:8]
print("largest residuals:", [(int(a[i]), round(float(R[i]/sd), 2)) for i in top])
