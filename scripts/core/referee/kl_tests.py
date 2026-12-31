import itertools, random, sys, cmath, math
import numpy as np
import mpmath as mp
mp.mp.dps = 60
random.seed(12345)

def e(x, q): return cmath.exp(2j*cmath.pi*x/q)

# ---------- 1. brute force straight from the definition, small rank ----------
def Kl_brute(n, a, q):
    s = 0j
    for xs in itertools.product(range(1, q), repeat=n-1):
        prod = 1
        for x in xs: prod = prod*x % q
        last = a*pow(prod, -1, q) % q
        s += e(sum(xs)+last, q)
    return s

def primitive_root(q):
    for g in range(2, q):
        if len({pow(g, k, q) for k in range(q-1)}) == q-1: return g

def gauss_all(q):
    """tau(chi_k) for chi_k(g^m)=e(km/(q-1)), k=0..q-2"""
    g = primitive_root(q)
    dlog = {pow(g, m, q): m for m in range(q-1)}
    taus = []
    for k in range(q-1):
        taus.append(sum(cmath.exp(2j*cmath.pi*k*dlog[x]/(q-1))*e(x, q) for x in range(1, q)))
    return g, dlog, taus

def test_small(n, q):
    Kl = {a: Kl_brute(n, a, q) for a in range(1, q)}
    g, dlog, taus = gauss_all(q)
    # Lemma 5(1)
    err1 = 0
    for a in range(1, q):
        v = sum(cmath.exp(-2j*cmath.pi*k*dlog[a]/(q-1))*taus[k]**n for k in range(q-1))/(q-1)
        err1 = max(err1, abs(v-Kl[a]))
    norm = q**(-(n-1)/2)
    kl = {a: Kl[a]*norm for a in range(1, q)}; kl[0] = 0
    # Lemma 5(2)  (only claimed for odd n)
    err2 = max(abs(kl[(-a) % q]-kl[a].conjugate()) for a in range(1, q))
    # Deligne
    dl = max(abs(kl[a]) for a in range(1, q))
    # Lemma 5(3) for all pairs
    err3 = 0
    for a in range(1, q):
        for b in range(1, q):
            c = sum(kl[a*r % q]*kl[b*r % q].conjugate() for r in range(1, q))
            pred = q*(a == b) - q/(q-1) + q**(-(n-1))/(q-1)
            err3 = max(err3, abs(c-pred))
    # Corollaries 6 and 6+, random sets of integers (collisions allowed)
    err6 = err6p = 0
    for trial in range(40):
        N = random.randint(1, 6)
        ints = random.sample([m for m in range(1, 6*q) if m % q != 0], N)   # distinct integers, residues may collide
        coll = sum(1 for x in ints for y in ints if x != y and (x-y) % q == 0)
        collm = sum(1 for x in ints for y in ints if (x+y) % q == 0)
        K = [sum(kl[x*r % q] for x in ints) for r in range(q)]
        Kp = [sum(kl[x*r % q]+kl[(-x*r) % q] for x in ints) for r in range(q)]
        s6 = sum(abs(z)**2 for z in K)
        p6 = q*(N+coll) - q/(q-1)*N*N + q**(-(n-1))/(q-1)*N*N
        s6p = sum(abs(z)**2 for z in Kp)
        p6p = 2*q*(N+coll+collm) - 4*q/(q-1)*N*N + 4*q**(-(n-1))/(q-1)*N*N
        err6 = max(err6, abs(s6-p6)); err6p = max(err6p, abs(s6p-p6p))
        if n % 2 == 1:
            assert max(abs(z.imag) for z in Kp) < 1e-9   # K^+ real for odd rank
            # even-character projection: (2/(q-1)) sum_{chi even} chibar(c) (tau/sqrt q)^n = q^{-1/2}(kl(c)+conj kl(c))
    errproj = 0
    for c in range(1, q):
        v = 2/(q-1)*sum(cmath.exp(-2j*cmath.pi*k*dlog[c]/(q-1))*(taus[k]/math.sqrt(q))**n for k in range(0, q-1, 2))
        errproj = max(errproj, abs(v - q**-0.5*(kl[c]+kl[(-c) % q])))
    print(f"rank {n:2d} q={q:3d}: 5(1) err {err1:.1e} | 5(2) err {err2:.1e}{'' if n%2 else ' (even rank: not claimed)'} | max|kl| {dl:.3f} (Deligne {n}) | 5(3) err {err3:.1e} | Cor6 err {err6:.1e} | Cor6+ err {err6p:.1e} | even-proj err {errproj:.1e}")

for (n, q) in [(2, 7), (2, 11), (3, 5), (3, 7), (3, 11), (3, 13), (4, 5), (4, 7), (5, 5), (5, 7), (5, 11), (7, 5), (7, 7)]:
    test_small(n, q)

# ---------- 2. rank 15, exact integer arithmetic (no Gauss sums): counts c[k][j] = #{x_1..x_15 : prod = g^k, sum = j} ----------
def exact_counts(n, q):
    g = primitive_root(q)
    pw = [pow(g, k, q) for k in range(q-1)]
    c = np.zeros((q-1, q), dtype=object); c[:, :] = 0
    for k in range(q-1): c[k, pw[k]] = 1
    for step in range(n-1):
        new = np.zeros((q-1, q), dtype=object); new[:, :] = 0
        for l in range(q-1):
            new = new + np.roll(np.roll(c, l, axis=0), pw[l], axis=1)
        c = new
    return g, pw, c

def test_rank15_exact(q, n=15):
    g, pw, c = exact_counts(n, q)
    assert sum(int(x) for x in c.flatten()) == (q-1)**n
    dlog = {pw[k]: k for k in range(q-1)}
    # exact Lemma 5(3): for shift s (b = a g^s):  sum_r Kl(ar) conj Kl(br) = sum_k D_s[k] zeta^k
    bad = 0
    I_diag = q**n - (q**n - 1)//(q-1)
    I_off = -(q**n - 1)//(q-1)
    shifts = list(range(q-1)) if q <= 31 else [0, 1, 2, 5, (q-1)//2, q-2]
    for s in shifts:
        cs = np.roll(c, -s, axis=0)   # cs[r] = c[r+s]
        D = [int(np.sum(c*np.roll(cs, k, axis=1))) for k in range(q)]   # sum_{r,j} c[r][j] c[r+s][j-k]
        # element sum_k D[k] zeta^k is the integer I  iff  D[1]=...=D[q-1] and D[0]-D[1]=I
        I = I_diag if s == 0 else I_off
        ok = all(D[k] == D[1] for k in range(1, q)) and D[0]-D[1] == I
        if not ok: bad += 1
    print(f"rank {n} q={q}: EXACT integer check of Lemma 5(3) (after multiplying by q^14) for shifts {shifts if len(shifts)<8 else 'all'}: {'all pass' if bad==0 else str(bad)+' FAIL'}")
    # exact 5(2): Kl(-a) = conj Kl(a)  <=>  c[k+(q-1)/2][j] = c[k][-j]
    ok2 = all(c[(k+(q-1)//2) % (q-1), j] == c[k, (-j) % q] for k in range(q-1) for j in range(q))
    print(f"   exact Lemma 5(2) Kl(-a)=conj Kl(a): {ok2}")
    # high-precision values
    zeta = [mp.e**(2j*mp.pi*j/q) for j in range(q)]
    Kl = {pw[k]: mp.fsum(int(c[k, j])*zeta[j] for j in range(q)) for k in range(q-1)}
    kl = {a: Kl[a]/mp.mpf(q)**7 for a in Kl}; kl[0] = mp.mpc(0)
    print(f"   max|kl| = {mp.nstr(max(abs(kl[a]) for a in range(1,q)), 6)} (Deligne: 15)")
    # Lemma 5(1) through Gauss sums at 60 digits
    taus = []
    for k in range(q-1):
        taus.append(mp.fsum(mp.e**(2j*mp.pi*k*dlog[x]/(q-1))*zeta[x] for x in range(1, q)))
    err1 = max(abs(mp.fsum(mp.e**(-2j*mp.pi*k*dlog[a]/(q-1))*taus[k]**15 for k in range(q-1))/(q-1) - Kl[a]) for a in range(1, q))
    print(f"   Lemma 5(1) Gauss-sum formula vs direct count: max abs err {mp.nstr(err1, 3)} (|Kl| ~ {mp.nstr(mp.mpf(q)**7,3)})")
    errproj = max(abs(2/mp.mpf(q-1)*mp.fsum(mp.e**(-2j*mp.pi*k*dlog[cc]/(q-1))*(taus[k]/mp.sqrt(q))**15 for k in range(0, q-1, 2)) - (kl[cc]+mp.conj(kl[cc]))/mp.sqrt(q)) for cc in range(1, q))
    print(f"   even-character projection identity (used for (6.2)): max err {mp.nstr(errproj,3)}")
    # Cor 6, 6+ with and without collisions
    worst6 = worst6p = mp.mpf(0)
    for trial in range(30):
        N = random.randint(1, 12)
        if trial % 3 == 0:
            ints = random.sample([m for m in range(1, 3*q) if m % q], N)                # collisions n==n' and n==-n' both possible
        elif trial % 3 == 1:
            base = random.sample(range(1, (q-1)//2), min(N, (q-1)//2-1)); ints = base     # 2N residues +-n distinct
        else:
            x = random.randrange(1, q); ints = list({x, q-x, x+q, random.randrange(1, q)})  # forced collisions
        N = len(ints)
        coll = sum(1 for x in ints for y in ints if x != y and (x-y) % q == 0)
        collm = sum(1 for x in ints for y in ints if (x+y) % q == 0)
        K = [mp.fsum(kl[x*r % q] for x in ints) for r in range(q)]
        Kp = [mp.fsum(kl[x*r % q]+kl[(-x*r) % q] for x in ints) for r in range(q)]
        s6 = mp.fsum(abs(z)**2 for z in K)
        p6 = q*(N+coll) - mp.mpf(q)/(q-1)*N*N + mp.mpf(q)**(-14)/(q-1)*N*N
        s6p = mp.fsum(abs(z)**2 for z in Kp)
        p6p = 2*q*(N+coll+collm) - 4*mp.mpf(q)/(q-1)*N*N + 4*mp.mpf(q)**(-14)/(q-1)*N*N
        worst6 = max(worst6, abs(s6-p6)); worst6p = max(worst6p, abs(s6p-p6p))
        assert max(abs(mp.im(z)) for z in Kp) < mp.mpf(10)**-40
        assert s6 <= q*(N+coll) and s6p <= 2*q*(N+coll+collm)
    print(f"   Cor 6 max err {mp.nstr(worst6,3)},  Cor 6+ max err {mp.nstr(worst6p,3)}  (30 random sets incl. collisions; K^+ real; upper bounds hold)")

for q in [53, 59]:
    test_rank15_exact(q)

# ---------- 3. rank 15 through the Gauss-sum formula only, q ~ 100 ----------
def test_rank15_gauss(q):
    g = primitive_root(q); pw = [pow(g, k, q) for k in range(q-1)]; dlog = {pw[k]: k for k in range(q-1)}
    zeta = [mp.e**(2j*mp.pi*j/q) for j in range(q)]
    taus = [mp.fsum(mp.e**(2j*mp.pi*k*dlog[x]/(q-1))*zeta[x] for x in range(1, q)) for k in range(q-1)]
    assert abs(taus[0]+1) < mp.mpf(10)**-50 and all(abs(abs(t)**2-q) < mp.mpf(10)**-45 for t in taus[1:])
    kl = {a: mp.fsum(mp.e**(-2j*mp.pi*k*dlog[a]/(q-1))*taus[k]**15 for k in range(q-1))/(q-1)/mp.mpf(q)**7 for a in range(1, q)}
    kl[0] = mp.mpc(0)
    e2 = max(abs(kl[(-a) % q]-mp.conj(kl[a])) for a in range(1, q))
    worst = mp.mpf(0)
    for (a, b) in [(1, 1), (3, 3), (1, 2), (5, 17), (7, q-7), (2, q-1)]:
        cc = mp.fsum(kl[a*r % q]*mp.conj(kl[b*r % q]) for r in range(1, q))
        pred = q*(a == b) - mp.mpf(q)/(q-1) + mp.mpf(q)**-14/(q-1)
        worst = max(worst, abs(cc-pred))
    ints = [5, q-5, 12]
    Kp = [mp.fsum(kl[x*r % q]+kl[(-x*r) % q] for x in ints) for r in range(q)]
    s = mp.fsum(abs(z)**2 for z in Kp)
    print(f"rank 15 q={q} (Gauss sums, 60 digits): max|kl|={mp.nstr(max(abs(kl[a]) for a in range(1,q)),4)}; 5(2) err {mp.nstr(e2,3)}; 5(3) err {mp.nstr(worst,3)}; draft's set {{5,q-5,12}}: sum K+^2 = {mp.nstr(s,10)} (draft: {'973.6400' if q==101 else '993.6471'})")

for q in [101, 103]:
    test_rank15_gauss(q)
