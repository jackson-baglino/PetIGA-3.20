import json
JOBS = [
    ('inputs/S039_answer.json', ['eps_v', 'epsilon_v', 'G_lim', 'limiter', 'G_{lim}']),
    ('inputs/S043_answer.json', ['delta_w', 'initial', 'grain_value', 'questions']),
]
def walk(o, pats, path=''):
    if isinstance(o, dict):
        for k, v in o.items():
            walk(v, pats, path + '/' + str(k))
    elif isinstance(o, list):
        for i, v in enumerate(o):
            walk(v, pats, path + '/' + str(i))
    elif isinstance(o, str):
        for p in pats:
            if p in o:
                print(path, '::', o[:1500])
                print()
                break
for f, pats in JOBS:
    print('=====', f)
    d = json.load(open(f))
    walk(d, pats)
