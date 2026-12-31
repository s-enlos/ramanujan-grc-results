from collections import Counter
from fractions import Fraction as F
from math import comb
import random
# weights (exponents e of alpha) of Sym^2(Sym^4) and Sym^4 (x) Sym^4
w4 = [4,2,0,-2,-4]
sym2 = Counter(w4[i]+w4[j] for i in range(5) for j in range(i,5))
tens = Counter(a-b for a in w4 for b in w4)
claimed = Counter(list(range(8,-9,-2))+list(range(4,-5,-2))+[0])
print("Sym^2(Sym^4) weights:", sorted(sym2.items()), " = Sym^8+Sym^4+Sym^0:", sym2==claimed, " count", sum(sym2.values()))
print("Sym^4 x Sym^4 weights:", sorted(tens.items()), " count", sum(tens.values()))
print("sub-multiset:", all(sym2[e] <= tens[e] for e in sym2))
def h(k, xs):       # complete homogeneous symmetric polynomial via power series
    c = [F(1)]+[F(0)]*k
    for x in xs:
        for j in range(1, k+1): c[j] += x*c[j-1]
    return c[k]
random.seed(1); ok = True
for trial in range(200):
    al = F(random.randint(-400, 400), 100)
    if al == 0 or abs(al) == 1: continue
    A = [al**e for e in sym2.elements()]; C = [al**e for e in tens.elements()]
    for k in range(0, 9):
        a, c = h(k, A), h(k, C)
        top = max(abs(al), 1/abs(al))**(8*k)
        ok &= (0 < a <= c) and (a <= comb(k+14, 14)*top) and (k != 1 or a >= al**8 + al**-8)
print("0 < a(p^k) <= c(p^k), a(p^k) <= d_15(p^k) max|alpha|^{8k}, a(p) >= alpha^8+alpha^-8  (200 random real alpha, k<=8):", ok)
