import sys
sys.path.insert(0, 'scratch')
import check
txt = check.check_result()
print(txt[txt.index('g_a(phi(x, y, z, t)) - Min'):][:700])
