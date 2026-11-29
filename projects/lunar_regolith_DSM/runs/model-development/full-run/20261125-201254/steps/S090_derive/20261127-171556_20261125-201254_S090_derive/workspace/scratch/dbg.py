import mpmath as mp
mp.mp.dps = 30
ka, kr = mp.mpf('0.02'), mp.mpf('1.7')
psi = lambda y: mp.exp(y)/2 if y < 0 else 1 - mp.exp(-y)/2
for dwv in (mp.mpf(0), mp.mpf('1e-6'), mp.mpf('1e-3')):
    kw = lambda y: (dwv + (1 - dwv)*psi(y))*ka + (1 - dwv - (1 - dwv)*psi(y))*kr
    krw = dwv*ka + (1 - dwv)*kr
    f = lambda y: 1/kw(y) - (1/ka if y > 0 else 1/krw)
    for y in (-30, -5, -0.1, 0.1, 5, 30):
        print(float(dwv), y, mp.nstr(f(y), 8))
    M1 = mp.quad(f, [-mp.inf, -10, 0])
    M2 = mp.quad(f, [0, 10, mp.inf])
    print('M', float(dwv), mp.nstr(-ka*(M1+M2), 12))
