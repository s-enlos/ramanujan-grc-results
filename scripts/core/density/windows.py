from fractions import Fraction as F
KS=F(7,64)
# (name, D, w, status)
L=[("pi",2,1,"known"),("Sym2",3,2,"known"),("Sym3",4,3,"known"),("Sym4",5,4,"known"),
("pi x pi",4,2,"known"),("pi x Sym2",6,3,"known"),("pi x Sym3",8,4,"known"),("pi x Sym4",10,5,"known"),
("Sym2 x Sym2",9,4,"known"),("Sym2 x Sym3",12,5,"known"),("Sym2 x Sym4",15,6,"known"),
("Sym3 x Sym3",16,6,"known"),("Sym3 x Sym4",20,7,"known"),("Sym4 x Sym4",25,8,"known"),
("Sym2(Sym4)",15,8,"known (I2+)"),("wedge2(Sym4)=Sym2(Sym3)",10,6,"known"),
("Sym2 (x) wedge2 Sym4 [E7]",30,8,"LS"),("pi(x)Sym2(x)Sym4 [E8]",30,7,"LS"),
("Sym8 (hyp.)",9,8,"OPEN"),("Sym8+Sym4 (hyp.)",14,8,"OPEN"),("E8 A3xA4 (needs W9)",40,9,"cond."),("Sym5xSym5 (hyp.)",36,10,"OPEN")]
print("name | D | w | window low (D-2)/(wD) | window high (D-1)/(w(D+1)) | low<7/64? | beats-W8 threshold (D-2)/((D+1)w-8)")
for n,D,w,st in L:
    lo=F(D-2,w*D); hi=F(D-1,w*(D+1))
    den=(D+1)*w-8
    thr = F(D-2,den) if den>0 else None
    print(f"{n} | {D} | {w} | {lo} = {float(lo):.5f} | {hi} = {float(hi):.5f} | {lo<KS} | {thr} = {float(thr) if thr is not None else float('nan'):.5f} | {st}")
