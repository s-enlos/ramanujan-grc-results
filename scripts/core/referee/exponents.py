from fractions import Fraction as F
import sympy as sp

print("=== Theorem A exponent ===")
u = sp.symbols('u')
up = u  # u' -> u
# N^{1/2} << X^{-8 sigma} Q^7 (1+Q^{1/2} Y^{-1/16}),  8 sigma = 1-u, Q = X^u, Y = X^{15u-1}
half = 7*u - (1 - u) + (u/2 - (15*u - 1)/sp.Integer(16))
beta1 = sp.simplify(2*half)
print("beta_1(u) =", sp.factor(beta1), " ; claimed (121u-15)/8 :", sp.simplify(beta1 - (121*u-15)/8) == 0)
print("Q^{1/2}Y^{-1/16} exponent:", sp.simplify(u/2 - (15*u-1)/sp.Integer(16)), " claimed (1-7u)/16")
print("beta_1 in sigma:", sp.simplify(beta1.subs(u, 1-8*sp.symbols('sigma'))), " claimed 13.25-121 sigma")
sol = sp.solve(sp.Eq(beta1, u), u)
print("beta_1(u)=u at u =", sol, "-> sigma =", [(1-s)/8 for s in sol], " claimed u=15/113, sigma=49/452")
print("beta_1(1/8) =", beta1.subs(u, sp.Rational(1,8)), " claimed 1/64")
print("u<1/7 <-> sigma >", (1-sp.Rational(1,7))/8, " claimed 3/28")
print("49/452 =", float(F(49,452)), " 7/64 =", float(F(7,64)), " 17/156 =", float(F(17,156)))
print("window A: 7/64-49/452 =", F(7,64)-F(49,452), " claimed 7/7232")
print("window A': 7/64-13/120 =", F(7,64)-F(13,120))
print("beta_1 = 0 at u =", sp.solve(beta1, u), " sigma =", [(1-s)/8 for s in sp.solve(beta1,u)], float((1-F(15,121))/8))

print("\n=== Proposition 8.4 / general d ===")
d = sp.symbols('d')
excess = u - (15*u - 1)*(2 - d)   # 2 * exponent of Q^{1/2}Y^{(d-2)/2}
print("2*expo(Q^{1/2}Y^{(d-2)/2}) =", sp.expand(2*(u/2 + (15*u-1)*(d-2)/2)), " vs ", sp.expand(excess))
print("d=15/8:", sp.simplify(excess.subs(d, sp.Rational(15,8))), " claimed (1-7u)/8")
beta_d = 16*u - 2 + excess
uj = sp.solve(sp.Eq(beta_d, u), u)[0]
print("junction u_j(d) =", sp.simplify(uj), " claimed d/(15d-14)")
print("u_j(15/8) =", uj.subs(d, sp.Rational(15,8)), " u_j(28/15) =", uj.subs(d, sp.Rational(28,15)))
val = sp.simplify((2 - 2*u + beta_d).subs(u, uj))
Phi = 2 - d/(15*d - 14)
print("16 sigma + mu at junction =", sp.simplify(val), " ; equals Phi:", sp.simplify(val - Phi) == 0)
print("increasing branch 16sigma+beta_d =", sp.expand(2-2*u+beta_d), " claimed 15u(d-1)+(2-d):", sp.simplify(2-2*u+beta_d-(15*u*(d-1)+2-d))==0)
print("d-Phi(d) =", sp.factor(sp.together(d - Phi)), " claimed (15d-28)(d-1)/(15d-14)")
print("Phi'(d) =", sp.simplify(sp.diff(Phi, d)), " claimed 14/(15d-14)^2 ; at 28/15:", sp.diff(Phi,d).subs(d, sp.Rational(28,15)))
print("fixed points:", sp.solve(sp.Eq(Phi, d), d))

def Phi_f(x): return 2 - x/(15*x - 14)
dk = F(15,8); ds = F(28,15)
print("d0-d* =", dk-ds)
for k in range(6):
    print(f"  d_{k} = {dk}  ({float(dk):.10f}),  d_k-d* = {float(dk-ds):.3e}  bound 14^-k/120 = {float(F(1,120)/14**k):.3e}  ok={dk-ds <= F(1,120)/14**k}")
    dk = Phi_f(dk)

print("\n=== numerical check of Lemma 8.5 sup on a fine grid (exact fractions) ===")
def beta_d_f(uu, dd): return 16*uu - 2 + max(F(0), uu - (15*uu-1)*(2-dd))
for dd in [F(15,8), F(211,113), F(2955,1583), F(28,15), F(187,100)]:
    best = None
    n = 20000
    for i in range(1, n+1):
        # sigma in (0,7/64]
        sig = F(7,64)*F(i,n)
        uu = 1 - 8*sig
        v = 16*sig + min(uu, beta_d_f(uu, dd))
        if best is None or v > best[0]: best = (v, sig, uu)
    print(f"  d={dd}: grid sup = {float(best[0]):.9f} at u={float(best[2]):.6f};  Phi(d) = {float(Phi_f(dd)):.9f}; u_j={float(dd/(15*dd-14)):.6f}; grid<=Phi: {best[0] <= Phi_f(dd)}")
    # also check min(u, beta_d) >= 0 on the range
    mn = min(min(1-8*F(7,64)*F(i,n), beta_d_f(1-8*F(7,64)*F(i,n), dd)) for i in range(1,n+1))
    print("     min of mu_d on range:", float(mn))

print("\n=== Theorem A' ===")
bstar = lambda uu: 16*uu - 2 + max(F(0), F(2,15) - uu)
print("beta*(1/8) =", bstar(F(1,8)), " claimed 1/120")
print("beta_{d*}: u-(15u-1)(2-28/15) =", sp.simplify(excess.subs(d, sp.Rational(28,15))), " claimed 2/15-u")
print("15u-28/15 = u at u =", sp.solve(sp.Eq(15*u - sp.Rational(28,15), u), u), " sigma =", (1-F(2,15))/8, " claimed 13/120")
print("13/120 =", float(F(13,120)))
print("7/60 threshold: 16*theta = d* <-> theta =", ds/16)

print("\n=== Theorem B ===")
t = sp.symbols('t', positive=True)
beta_t = 16*u - 2 + (1 - 7*u)/(8*t)
cond = sp.simplify((sp.Rational(1,1)*u/(2*t) - beta_t)*8*t)
print("8t*(u/(2t)-beta_t) =", sp.expand(cond), " ; claimed  (11u-1) - 16t(8u-1):", sp.expand(11*u-1-16*t*(8*u-1)-cond)==0)
print("t=2: threshold u =", sp.solve(sp.Eq(beta_t.subs(t,2), u/4), u), " sigma =", (1-F(31,245))/8, " claimed 107/980")
print("beta_7(1/8) =", beta_t.subs({t:7, u:sp.Rational(1,8)}), " claimed 1/448")
tstar = (11*u - 1)/(16*(8*u - 1))
print("envelope:", sp.factor(sp.simplify(beta_t.subs(t, tstar))), " claimed 8u(8u-1)/(11u-1)")
print("107/980 =", float(F(107,980)))

print("\n=== scenario checks ===")
# single exceptional prime p0 with theta=7/64: number of integers n~X with a(n) >= X^{8 sigma} is ~ X^{(8u-1)/7}
for uu in [F(1,8), F(13,100), F(15,113), F(2,15), F(14,100)]:
    print(f"  u={float(uu):.5f}: single-prime scenario exponent (8u-1)/7 = {float((8*uu-1)/7):.5f};  beta_1 = {float((121*uu-15)/8):.5f}; beta* = {float(bstar(uu)):.5f}; 16u-2 = {float(16*uu-2):.5f}; W8 = {float(uu):.5f}")
# N=1 : X^{8 sigma} << X^{1-u'} + X^{7u'} ; optimum u'=1/8 -> sigma <= 7/64
print("  N=1: balance 1-u' = 7u' at u' =", sp.solve(sp.Eq(1-u, 7*u), u), "-> 8 sigma <= 7/8, sigma <=", F(7,8)/8)
# exponent bookkeeping at sigma=7/64
uu = F(1,8); print("  at u=1/8: Y exponent 15u-1 =", 15*uu-1, " Q^{1/2}Y^{-1/16} =", uu/2-(15*uu-1)/16, " (claimed 1/128)")
