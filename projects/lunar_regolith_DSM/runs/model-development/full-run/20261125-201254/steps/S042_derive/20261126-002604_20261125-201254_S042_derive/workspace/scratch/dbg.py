import mpmath as mp
K_I, K_A = 2.29, 0.02
phi0 = lambda e: (1 - mp.tanh(e / mp.sqrt(2))) / 2
invk = lambda e: phi0(e) / K_I + (1 - phi0(e)) / K_A
for a in [20, 40, 60]:
    print(a, mp.quad(lambda e: invk(e) - 1 / K_A, [0, a]), mp.quad(lambda e: invk(e) - 1 / K_I, [-a, 0]))
print(mp.quad(lambda e: invk(e) - 1 / K_A, [0, mp.inf]), mp.quad(lambda e: invk(e) - 1 / K_I, [-mp.inf, 0]))
print(phi0(mp.mpf(-1e5)), phi0(mp.mpf(1e5)), invk(mp.mpf(-1e5)) - 1/K_I)
