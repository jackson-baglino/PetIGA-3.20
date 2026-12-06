import random, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check as C

rng = random.Random(7)
worst = (0, None)
for TC in (-80.0, -40.0, 0.0):
    for alpha in (1e-4, 1e-3, 1.0):
        for th in (math.radians(20), math.radians(90), math.radians(160)):
            env = C.param_env(TC, alpha, th)
            for _ in range(4):
                s, _ = C.rand_state(env, rng)
                mod, E = C.eval_all(s, env); ref = C.ref_parts(s, env)
                a = [mod['T'][0]] + mod['T'][1]; b = [ref['T'][0]] + ref['T'][1]
                for i, (x, y) in enumerate(zip(a, b)):
                    r = abs(x - y) / abs(y)
                    if r > worst[0]:
                        worst = (r, (TC, alpha, i, x, y, E['dC_dt'], E['L_sub'] * E['dm_dt'], E['de_dt']))
print(worst)
