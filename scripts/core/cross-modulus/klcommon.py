"""Common helpers. Exact hyper-Kloosterman tables through Gauss sums (FFT).

kl_n(a;q) = q^{-(n-1)/2} * sum_{x_1...x_n = a} e((x_1+...+x_n)/q),  q prime, a != 0, kl_n(0;q) := 0.
For odd n, conj(kl_n(a)) = kl_n(-a), so K_q^+(a) = kl_n(a)+kl_n(-a) = 2 Re kl_n(a).
Evidence only; nothing here is a proof.
"""
import numpy as np
from math import comb


def primes_between(lo, hi):
    """primes p with lo < p <= hi"""
    out = []
    for p in range(max(lo + 1, 2), hi + 1):
        if all(p % d for d in range(2, int(p ** 0.5) + 1)):
            out.append(p)
    return out


def primitive_root(q):
    fac, m, d = [], q - 1, 2
    while d * d <= m:
        if m % d == 0:
            fac.append(d)
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        fac.append(m)
    for g in range(2, q):
        if all(pow(g, (q - 1) // f, q) != 1 for f in fac):
            return g
    raise ValueError(q)


def kl_table(q, n):
    """complex array T of length q, T[a] = kl_n(a;q), T[0] = 0."""
    g = primitive_root(q)
    N = q - 1
    powers = np.empty(N, dtype=np.int64)
    x = 1
    for k in range(N):
        powers[k] = x
        x = (x * g) % q
    u = np.exp(2j * np.pi * powers / q)
    tau = np.fft.ifft(u) * N          # tau_j = sum_k e(g^k/q) e(jk/N)
    kl = np.fft.fft(tau ** n) / N     # Kl_n(g^k) = (1/N) sum_j tau_j^n e(-jk/N)
    T = np.zeros(q, dtype=complex)
    T[powers] = kl / q ** ((n - 1) / 2)
    return T


def kplus_table(q, n):
    """real array: K_q^+(a) = 2 Re kl_n(a;q) (n odd), K(0)=0."""
    return np.ascontiguousarray(2 * kl_table(q, n).real)


def brute_kl3(q, a):
    """direct check for n=3"""
    s = 0
    inv = [0] + [pow(x, q - 2, q) for x in range(1, q)]
    for x in range(1, q):
        for y in range(1, q):
            z = (a * inv[(x * y) % q]) % q
            s += np.exp(2j * np.pi * (x + y + z) / q)
    return s / q


def independent_moments(tabs, kmax):
    """exact raw moments E[S^k], k<=kmax, of S = sum_q X_q with X_q uniform on the table tabs[q]
    (this is the full-period average of b, by the Chinese remainder theorem)."""
    mom = [1.0] + [0.0] * kmax
    for T in tabs:
        pm = [float(np.mean(T ** j)) for j in range(kmax + 1)]
        new = [0.0] * (kmax + 1)
        for k in range(kmax + 1):
            new[k] = sum(comb(k, j) * mom[j] * pm[k - j] for j in range(k + 1))
        mom = new
    return mom


def b_values(tabs, qs, start, length, c=1, xi=None):
    """b(c*m) for m = start+1 .. start+length (start may be a huge Python int)."""
    out = np.zeros(length)
    base = np.arange(1, length + 1, dtype=np.int64)
    for i, (q, T) in enumerate(zip(qs, tabs)):
        idx = ((start % q) + base) % q
        idx = (idx * (c % q)) % q
        v = T[idx]
        out += v if xi is None else xi[i] * v
    return out


def elem_sym_sums(tabs, qs, start, length, kmax, c=1, chunk=1 << 20):
    """sum over m in (start, start+length] of e_k(K_q(cm) : q), k = 0..kmax (float64)."""
    tot = np.zeros(kmax + 1)
    done = 0
    while done < length:
        n = min(chunk, length - done)
        base = np.arange(1, n + 1, dtype=np.int64)
        e = [np.ones(n)] + [np.zeros(n) for _ in range(kmax)]
        for q, T in zip(qs, tabs):
            idx = (((start + done) % q) + base) % q
            idx = (idx * (c % q)) % q
            x = T[idx]
            for k in range(kmax, 0, -1):
                e[k] += e[k - 1] * x
        tot += np.array([a.sum() for a in e])
        done += n
    return tot


def elem_sym_of(vals, kmax):
    e = [1.0] + [0.0] * kmax
    for v in vals:
        for k in range(kmax, 0, -1):
            e[k] += e[k - 1] * v
    return e
