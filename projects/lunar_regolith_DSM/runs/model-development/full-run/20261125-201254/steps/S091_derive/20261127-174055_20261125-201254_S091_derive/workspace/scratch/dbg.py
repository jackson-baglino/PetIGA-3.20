import mpmath as mp
mp.mp.dps = 30
ka, kr = mp.mpf('0.02'), mp.mpf('1.7')


def psi(yy):
    return mp.e**yy / 2 if yy < 0 else 1 - mp.e**(-yy) / 2


def mra(dw):
    def kw(yy):
        return ka * (dw + (1 - dw) * psi(yy)) + kr * (1 - dw) * (1 - psi(yy))
    krw = ka * dw + kr * (1 - dw)
    for yy in [-40, -10, -1, -0.1]:
        print('  y', yy, 'integrand', 1 / kw(mp.mpf(yy)) - 1 / krw)
    g = mp.quad(lambda yy: 1 / kw(yy) - 1 / krw, [-mp.inf, -20, -5, 0])
    pz = mp.quad(lambda yy: 1 / kw(yy) - 1 / ka, [0, 5, 20, mp.inf])
    return g, pz, -ka * (g + pz)


for dw in [mp.mpf(0), mp.mpf('1e-6')]:
    print(dw, mra(dw))
