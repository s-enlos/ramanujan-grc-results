import mpmath as mp
mp.mp.dps = 30
GR = lambda s: mp.pi**(-s/2)*mp.gamma(s/2)
G = lambda s: (GR(1-s)/GR(s))**3
Vt = lambda s: mp.gamma((s+2)/2)/2
def W(z, c=-0.5):
    f = lambda t: G(c+1j*t)*Vt(c+1j*t)*mp.mpf(z)**(c+1j*t)
    return mp.quad(f, mp.linspace(-80, 80, 161))/(2*mp.pi)
for z in ['1e-1','1e-2','1e-3','1e-4','1e-5']:
    w1 = W(z); w2 = W(z, 0.9)   # contour at Re s = 0.9 must give the same value (no pole in Re s < 1)
    print(z, mp.nstr(w1, 12), mp.nstr(w2, 12), ' W/z =', mp.nstr(w1.real/mp.mpf(z), 8), ' W/(z log^2 z) =', mp.nstr(w1.real/mp.mpf(z)/mp.log(z)**2, 6))
# residue at s=1 : W(z) = -Res_{s=1} G Vt z^s + O(z^3 log^2)
z = mp.mpf('1e-3')
res = mp.quad(lambda th: G(1+0.3*mp.e**(1j*th))*Vt(1+0.3*mp.e**(1j*th))*z**(1+0.3*mp.e**(1j*th))*0.3*mp.e**(1j*th), [0, 2*mp.pi])/(2*mp.pi)
print('minus residue at s=1, z=1e-3:', mp.nstr(-res, 12))
