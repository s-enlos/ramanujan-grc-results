import numpy as np, cmath, math, itertools
def kl3_table(q):
    # normalized kl_3(a;q) = q^{-1} Kl_3(a;q), Kl_3(a)=sum_{xyz=a} e((x+y+z)/q)
    e=np.exp(2j*np.pi*np.arange(q)/q)
    inv=[0]+[pow(x,q-2,q) for x in range(1,q)]
    K=np.zeros(q,dtype=complex)
    for x in range(1,q):
        for y in range(1,q):
            ixy=inv[(x*y)%q]
            for a in range(1,q):
                z=(a*ixy)%q
                K[a]+=e[(x+y+z)%q]
    return K/q
qs=[11,13,17,19,23,29,31,37]
tabs={q:kl3_table(q) for q in qs}
# check FT identity: sum_{m!=0} Kl_3(m) e(hm/q) = q*Kl_2(-hbar) - 1  (unnormalised)
q=23; K=tabs[q]*q
def kl2(a,q):
    return sum(cmath.exp(2j*math.pi*(x+a*pow(x,q-2,q))/q) for x in range(1,q))
for h in [1,5]:
    lhs=sum(K[m]*cmath.exp(2j*math.pi*h*m/q) for m in range(1,q))
    rhs=q*kl2((-pow(h,q-2,q))%q,q)-1
    print("FT check q=23 h=%d: |lhs-rhs|=%.2e |lhs|/q^{3/2}=%.3f"%(h,abs(lhs-rhs),abs(lhs)/q**1.5))
print("mean of kl_3 over m mod q (pred -(-1)^3... = (-1)^3/q^2 /1):",[ (round((tabs[q].sum()/q).real,6), round(-1/q**2,6)) for q in qs[:3]])
n=7
M=400000
m=np.arange(1,M+1)
B=np.zeros(M)
k2=0;k4=0;mean=0
for q in qs:
    Kp=(tabs[q][(n*np.arange(q))%q]+tabs[q][(-n*np.arange(q))%q]).real
    v=Kp[m%q]; B+=v
    mu=Kp.mean(); c2=((Kp-mu)**2).mean(); c4=((Kp-mu)**4).mean()
    mean+=mu; k2+=c2; k4+=c4-3*c2**2
Bc=B-mean
print("number of moduli",len(qs)," trivial sup bound",6*len(qs))
print("empirical E B^2 = %.4f  independent prediction = %.4f"%( (Bc**2).mean(),k2))
print("empirical E B^4 = %.4f  independent prediction = %.4f  (Gaussian 3k2^2=%.4f)"%((Bc**4).mean(),k4+3*k2**2,3*k2**2))
print("empirical E B^6 = %.2f  Gaussian 15 k2^3 = %.2f"%((Bc**6).mean(),15*k2**3))
print("max |B| = %.3f, sqrt(#q * 2) = %.3f"%(abs(B).max(),math.sqrt(2*len(qs))))
