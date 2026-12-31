from fractions import Fraction as F
import sympy as sp
u,s0,d0=sp.symbols('u sigma0 delta0',positive=True)
def solve_case(t,s0v,d0v):
    # 1-u = 7u - g(u), g=min(bulk,tail); solve on each branch and take consistent one
    bulk=u/2-4*s0v*(15*u-1)/t
    tail=d0v*(15*u-1-2*t*u)
    sols=[]
    for g,other in [(bulk,tail),(tail,bulk)]:
        r=sp.solve(sp.Eq(1-u,7*u-g),u)
        for x in r:
            if g.subs(u,x)<=other.subs(u,x) and g.subs(u,x)>0: sols.append((x,g.subs(u,x)))
    return sols
print("threshold sigma0 < t/56 at u=1/8:",[F(t,56) for t in (1,2,3)],[float(F(t,56)) for t in (1,2,3)])
print("completeness at u=1/8: 15u-1-2tu =",[F(7,8)-F(2*t,8) for t in (1,2,3,4)])
# (a) ideal: sigma0->0, delta0=1/8
for t in (1,2,3):
    for (x,g) in solve_case(t,sp.Rational(0),sp.Rational(1,8)):
        th=(1-x)/8; print("ideal t=%d: u=%s theta<=%s=%.6f gain g=%s"%(t,x,th,float(th),g))
# (b) W9 with no loss: delta0=sigma0 ; optimise sigma0 on grid of rationals
best=None
for t in (1,2,3):
    for k in range(1,600):
        sv=sp.Rational(k,10000)
        if sv>=sp.Rational(t,56): break
        for (x,g) in solve_case(t,sv,sv):
            th=(1-x)/8
            if best is None or th<best[0]: best=(th,t,sv,g)
print("W9 (no loss) => theta<=%.6f (exact %s) with t=%d sigma0=%s ; compare 7/64=%.6f, 13/123=%.6f"%(float(best[0]),best[0],best[1],best[2],7/64,13/123))
# (c) W9 with loss eta: delta0=sigma0-eta
for eta in [sp.Rational(1,100),sp.Rational(3,100),sp.Rational(332,10000),sp.Rational(5,100),sp.Rational(53,1000)]:
    best=None
    for t in (1,2,3):
        for k in range(1,600):
            sv=sp.Rational(k,10000)
            if sv<=eta: continue
            if sv>=sp.Rational(t,56): break
            for (x,g) in solve_case(t,sv,sv-eta):
                th=(1-x)/8
                if best is None or th<best[0]: best=(th,t,sv)
    print("W9 with loss eta=%s:"%eta, None if best is None else ("theta<=%.7f t=%d sigma0=%s"%(float(best[0]),best[1],best[2])))
# (d) density-form requirement compared to W9 route
print("needed: mu(sigma)<=1-8sigma-delta0 for sigma>=sigma0, some sigma0<3/56=%.5f; W9-route needs mu<=1.0332-9sigma i.e. saving sigma-0.0332 for all sigma>0.0332"%(3/56))
