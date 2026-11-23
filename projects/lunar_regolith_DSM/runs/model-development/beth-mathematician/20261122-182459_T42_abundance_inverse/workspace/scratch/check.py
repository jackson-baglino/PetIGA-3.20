import sympy as sp

a, v, m = sp.symbols('a v m', nonnegative=True)
Di, Dr, ri, rr = sp.symbols('D_ice D_reg rho_ice rho_reg', positive=True)

v_of_a = a*Di/(a*Di + (1 - a)*Dr)
m_of_v = v*ri/(v*ri + (1 - v)*rr)


def check_s1():
    # odds form of Eq 25: v/(1-v) = a/(1-a) * Di/Dr
    print("S1:", sp.simplify(v_of_a/(1 - v_of_a) - a/(1 - a)*Di/Dr))


def check_s2():
    print("S2:", sp.simplify(m_of_v/(1 - m_of_v) - v/(1 - v)*ri/rr))


def check_s3():
    # chain: m odds in terms of a
    m_of_a = m_of_v.subs(v, v_of_a)
    print("S3:", sp.simplify(m_of_a/(1 - m_of_a) - a/(1 - a)*Di*ri/(Dr*rr)))


def check_s4():
    a_res = m*Dr*rr/(m*Dr*rr + (1 - m)*Di*ri)
    sol = sp.solve(sp.Eq(m, m_of_v.subs(v, v_of_a)), a)
    print("S4 solve:", sol, [sp.simplify(s - a_res) for s in sol])
    # round trip
    print("S4 roundtrip:", sp.simplify(m_of_v.subs(v, v_of_a).subs(a, a_res) - m))
    print("S4 endpoints:", a_res.subs(m, 0), sp.simplify(a_res.subs(m, 1)))


def check_units():
    import pint
    u = pint.UnitRegistry()
    num = (1*u.m)*(1*u.kg/u.m**3)
    den = (1*u.m)*(1*u.kg/u.m**3)
    print("units of a:", (num/den).to_base_units())


check_s1(); check_s2(); check_s3(); check_s4(); check_units()
