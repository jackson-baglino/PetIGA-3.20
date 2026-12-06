import mpmath as mp
mp.mp.dps = 30
s = mp.mpf(2.29)/mp.mpf(0.02)
Ik = mp.quad(lambda p: 30*p**2*(1-p)**2*mp.log(1+(s-1)*p), [0, 0.5, 1])
print('I_kap', Ik)
Gg = (mp.mpf(47)/60 + Ik)/mp.sqrt(2)
print('G_g', Gg)
# direct definition: G_g = int 30p^2(1-p)^2 tau_g dp - g_g
tg = lambda p: -mp.log((s+1)*p/(1+(s-1)*p))/mp.sqrt(2)
Gg2 = mp.quad(lambda p: 30*p**2*(1-p)**2*tg(p), [0, 0.5, 1]) + mp.log(s+1)/mp.sqrt(2)
print('G_g direct', Gg2)
val = mp.quad(lambda u: mp.sech(u)**6*mp.log(mp.cosh(u)), [-mp.inf, 0, mp.inf])
print('int sech6 lncosh', val, 'K_hat', -15/(16*mp.sqrt(2))*val)
print(mp.identify(val, ['log(2)']))
print(mp.identify(val, ['log(2)','pi**2']))
# check via a: sech^6 ln cosh integral = d/dn int sech^n ... formula: int sech^n = B_n ; int sech^n ln cosh = -dB_n/dn
B = lambda n: mp.sqrt(mp.pi)*mp.gamma(n/2)/mp.gamma((n+1)/2)
print('-dB/dn at 6', -mp.diff(B, 6))
# closed form: -dB/dn = B_n/2 * (psi((n+1)/2) - psi(n/2))
print('B6/2 (psi(3.5)-psi(3))', B(6)/2*(mp.digamma(3.5)-mp.digamma(3)))
