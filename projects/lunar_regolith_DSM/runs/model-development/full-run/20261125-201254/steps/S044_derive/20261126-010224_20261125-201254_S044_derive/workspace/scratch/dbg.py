import sys, os
sys.path.insert(0, "scratch")
import sympy as sp
import check
new, old = check.build_result()
s = open("scratch/result_expr.txt").read()
rep = sp.sympify(s)
cs = sp.Symbol("cos_th")
print("new coeff:", sp.expand(new[2]).coeff(cs))
print("rep coeff:", sp.expand(rep[2]).coeff(cs))
print("old coeff:", sp.expand(old[2]).coeff(cs))
print(check.wet_term())
d = sp.expand(rep[2] - new[2])
print("diff terms:", len(sp.Add.make_args(d)))
for a in sp.Add.make_args(d)[:6]:
    print("  ", a)
print("free symbols rep:", sorted(map(str, rep[2].free_symbols)), [s.assumptions0.get('real') for s in rep[2].free_symbols])
print("free symbols new:", sorted(map(str, new[2].free_symbols)), [s.assumptions0.get('real') for s in new[2].free_symbols])
