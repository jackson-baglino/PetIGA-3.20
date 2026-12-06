import sympy as sp
R = open('scratch/result.txt').read().strip()
print('chars', len(R))
ns = {}
funcs = ['phi','psi_s','rho_v','T','w_wt','a_g','dS_sh','C_v','m_t','C_v_t','e_t','dm_dt','dC_dt','de_dt','w_dt','rho_vs','D_v']
for f in funcs: ns[f] = sp.Function(f)
e = sp.sympify(R, locals=ns)
print('entries', len(e))
e = sp.Tuple(*e)
names = sorted({s.name for s in e.free_symbols})
fn = sorted({type(a).__name__ for a in e.atoms(sp.Function)} | {type(a).__name__ for a in e.atoms(sp.core.function.AppliedUndef)})
print('symbols', names)
print('functions', fn)
print('bare e present:', 'e' in names or 'E' in names)
