import sympy as sp, mpmath as mp
p, a = sp.symbols('p a', positive=True)
s = sp.Rational(229, 2)  # k_i/k_a = 2.29/0.02 = 114.5
I = sp.integrate(30*p**2*(1-p)**2*sp.log(1+a*p), (p, 0, 1))
I = sp.simplify(I)
print('I_kap(a) =', I)
print('len', len(str(I)))
Ival = sp.N(I.subs(a, s-1), 15)
print('I_kap =', Ival)
Gg = (sp.Rational(47, 60) + Ival)/sp.sqrt(2)
print('G_g =', sp.N(Gg, 12))
# K_hat
mp.mp.dps = 30
f = lambda u: mp.sech(u)**6*mp.log(mp.cosh(u))
val = mp.quad(f, [-mp.inf, 0, mp.inf])
Khat = -15/(16*mp.sqrt(2))*val
print('int sech^6 ln cosh =', val, ' K_hat =', Khat)
print('identify:', mp.identify(val, ['log(2)']), mp.identify(val, ['log(2)', 'pi**2']))
u = sp.symbols('u', real=True)
try:
    r = sp.integrate(sp.sech(u)**6*sp.log(sp.cosh(u)), (u, 0, sp.oo))
    print('sympy:', r)
except Exception as e:
    print('sympy fail', e)
