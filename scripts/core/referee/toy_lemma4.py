"""
Toy model of Lemma 4 and of (6.1)-(6.2): replace L(s, Sym^4 pi, Sym^2) (degree 15) by zeta(s)^3 (degree 3).
Twists by even non-trivial chi mod q are L(s,chi)^3: entire, conductor q^3, root number (tau(chi)/sqrt q)^3,
gamma_0(s) = Gamma_R(s)^3 (mu_j = 0), eps_0 = 1.  So (I2+) holds classically with 15 -> 3 and the draft's
derivation can be tested numerically end to end:  partial L-function without the factor at 2, 4 dual sums
with c_i = (1,-3,3,-1), dual length Y = q^3/X, factor q^{3/2} q^{-1/2} = q, kernel kl_3 + conj.
Test function V(t) = t^2 exp(-t^2)  (Mellin transform Gamma((s+2)/2)/2); compact support is irrelevant for the identity.
"""
import numpy as np, cmath, math, itertools, sys
import mpmath as mp
mp.mp.dps = 30
def loggamma(arr):
    return np.array([complex(mp.loggamma(mp.mpc(complex(z)))) for z in np.asarray(arr).ravel()]).reshape(np.shape(arr))

def d3_table(M):
    d1 = np.ones(M+1, dtype=np.int64); d1[0] = 0
    d2 = np.zeros(M+1, dtype=np.int64)
    for a in range(1, M+1): d2[a::a] += 1
    d3 = np.zeros(M+1, dtype=np.int64)
    for a in range(1, M+1): d3[a::a] += d2[a]
    d3[0] = 0
    return d3

def V(t): return t*t*np.exp(-t*t)

# W(z) = (1/2 pi i) int_{(-1/2)} G(s) Vt(s) z^s ds
h = 0.04; Tmax = 90.0
tt = np.arange(-Tmax, Tmax+h/2, h)
ss = -0.5 + 1j*tt
def logGammaR(s): return -s/2*np.log(np.pi) + loggamma(s/2)
logF = 3*(logGammaR(1-ss) - logGammaR(ss)) + loggamma((ss+2)/2) + np.log(0.5)
Fvals = np.exp(logF)
def W(z):
    z = np.asarray(z, dtype=float)
    out = np.empty(z.shape, dtype=complex)
    lz = np.log(z)
    for a in range(0, len(z), 4000):
        blk = lz[a:a+4000]
        out[a:a+4000] = (np.exp(np.outer(blk, ss)) @ Fvals) * h/(2*np.pi)
    return out

def prim_root(q):
    for g in range(2, q):
        if len({pow(g, k, q) for k in range(q-1)}) == q-1: return g

def run(q, X, Nset, Mmax):
    g = prim_root(q); dlog = {pow(g, m, q): m for m in range(q-1)}
    def chi(k, n):
        n %= q
        return 0 if n == 0 else cmath.exp(2j*cmath.pi*k*dlog[n]/(q-1))
    tau = [sum(chi(k, x)*cmath.exp(2j*cmath.pi*x/q) for x in range(1, q)) for k in range(q-1)]
    nmax = int(X*8)
    d3 = d3_table(max(nmax, Mmax))
    Y = q**3/X
    c = [1, -3, 3, -1]
    ms = np.arange(1, Mmax+1)
    Wtab = [W(ms/(2**i*Y)) for i in range(4)]
    tail = max(abs(Wtab[i][-1]) for i in range(4))
    # small-z behaviour W(z) << z^{1-eps}
    zs = np.array([1e-1, 1e-2, 1e-3, 1e-4]); Wz = W(zs)
    print(f"q={q} X={X} Y={Y:.3f}: |W(z)|/z at z=1e-1..1e-4: {np.abs(Wz)/zs}   (W(z) << z^(1-eps): ratio grows only like log^2); |W| at cutoff {tail:.1e}")
    ns = np.arange(1, nmax+1)
    wV = d3[1:nmax+1]*V(ns/X)*(ns % 2 == 1)
    even_ks = [k for k in range(0, q-1, 2) if k != 0]
    worst = 0
    S_dir = {}; S_dual = {}
    for k in even_ks:
        chin = np.array([chi(k, n) for n in range(q)])
        S1 = np.sum(wV*chin[ns % q])
        dual = 0
        for i in range(4):
            dual += c[i]*chi(k, 2)**i*np.sum(d3[1:Mmax+1]/ms*np.conj(chin[ms % q])*Wtab[i])
        S2 = (tau[k]/math.sqrt(q))**3*q**1.5*dual
        S_dir[k] = S1; S_dual[k] = S2
        worst = max(worst, abs(S1-S2))
        print(f"   chi_{k}: S_chi direct = {S1:.9f}   dual (Lemma 4) = {S2:.9f}   |diff| = {abs(S1-S2):.2e}")
    # amplified identity
    N = len(Nset)
    T_def = 2/(q-1)*sum(sum(np.conj(chi(k, n)) for n in Nset)*S_dir[k] for k in even_ks)
    # (6.1): original side, exact form (trivial character subtracted exactly)
    T_orig = 0
    for n in Nset:
        sel = ((ns - n) % q == 0) | ((ns + n) % q == 0)
        T_orig += np.sum(wV[sel])
    T_orig -= 2/(q-1)*N*np.sum(wV*(ns % q != 0))
    # (6.2): dual side with kl_3
    Kl = np.zeros(q, dtype=complex)
    for a in range(1, q):
        Kl[a] = sum(cmath.exp(2j*cmath.pi*(x+y+a*pow(x*y, -1, q))/q) for x in range(1, q) for y in range(1, q))
    kl = Kl/q                      # q^{-(3-1)/2}
    def Kplus(r): return sum(kl[n*r % q] + kl[(-n*r) % q] for n in Nset)
    Kp = np.array([Kplus(r) for r in range(q)])
    assert np.max(np.abs(Kp.imag)) < 1e-10
    inv2 = pow(2, -1, q)
    T_dual = 0
    for i in range(4):
        idx = (pow(inv2, i, q)*ms) % q
        T_dual += c[i]*np.sum(d3[1:Mmax+1]/ms*Wtab[i]*Kp[idx])
    T_dual *= q                    # q^{3/2} * q^{-1/2}
    # subtract the trivial character (it is in the full even sum that produces K^+ but not in T_q)
    chi0 = 0
    for i in range(4):
        chi0 += c[i]*np.sum(d3[1:Mmax+1]/ms*Wtab[i]*(ms % q != 0))
    T_dual -= 2/(q-1)*N*(tau[0]/math.sqrt(q))**3*q**1.5*chi0
    print(f"   N={N} set {Nset}:  T_q by definition = {T_def:.9f}\n      original side (6.1) = {T_orig:.9f}\n      dual side (6.2), kernel q*K^+(2^-i m) = {T_dual:.9f}")
    return worst

run(7, 343.0, [3, 5, 17, 37], 60000)
run(11, 400.0, [3, 5, 23, 41, 19], 60000)
run(13, 700.0, [5, 21, 31], 60000)
