from fractions import Fraction as F
import sympy as sp
# ---- Q2: targets p^k * l, l ~ X^lam.  theta <= (14-lam)/(128(1-lam))
lam=sp.symbols('lam')
b=(14-lam)/(128*(1-lam))
print("Q2 bound(lam)=",sp.simplify(b)," derivative=",sp.factor(sp.diff(b,lam)))
for l in [F(0),F(1,100),F(1,10),F(1,2)]:
    print(" lam",l,"bound",F(14-l)/(128*(1-l)),float(F(14-l)/(128*(1-l))))
# general (D,w): loss per unit lam vs gain
D,w,th=sp.symbols('D w theta')
# w*th*(1-lam)*(1+(D-1)/2) + lam/2 <= (D-1)/2   -> th <= ((D-1)-lam)/(w(D+1)(1-lam))
bg=((D-1)-lam)/(w*(D+1)*(1-lam))
print("general bound:",bg," d/dlam at 0:",sp.simplify(sp.diff(bg,lam).subs(lam,0)))
# ---- Q3 envelope with d=15/8 and with d=28/15
u,t=sp.symbols('u t',positive=True)
for d in [sp.Rational(15,8),sp.Rational(28,15)]:
    excess=sp.simplify(u-(15*u-1)*(2-d))
    beta=16*u-2+excess/t
    # admissible: beta < u/(2t)
    tstar=sp.solve(sp.Eq(beta,u/(2*t)),t)[0]
    env=sp.simplify(beta.subs(t,tstar))
    print("d=",d," excess=",excess," t*=",sp.factor(tstar)," envelope=",sp.factor(env))
    print("   envelope<u iff u<",sp.solve(sp.Eq(env,u),u))
    # threshold for t=2 admissible
    print("   t=2 admissible iff u<",sp.solve(sp.Eq(tstar,2),u), " sigma>",[ (1-s)/8 for s in sp.solve(sp.Eq(tstar,2),u)])
# compare A' and B_t (d=28/15) on a grid, integer t>=2 admissible
def Ap(uu): return 15*uu-F(28,15)
def best(uu):
    bestv=Ap(uu); bt=1
    for tt in range(2,200):
        bv=16*uu-2+(F(2,15)-uu)/tt
        if bv< uu/(2*tt) and bv<bestv: bestv=bv; bt=tt
    return bestv,bt
for s in [F(7,64),F(1093,10000),F(1092,10000),F(1091,10000),F(109,1000),F(1085,10000)]:
    uu=1-8*s
    print(" sigma",float(s)," A'=",float(Ap(uu))," best(B_t,int t)=",float(best(uu)[0]),"t=",best(uu)[1]," W8=",float(uu))
