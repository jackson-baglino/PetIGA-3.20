import json, re
FILES = ['S031_choice.json', 'S031_answer.json', 'S038_answer.json', 'S046_answer.json', 'S048_answer.json', 'S049_answer.json']
PAT = re.compile(r'anti|phi_t|\\phi_t|G_\{?lim|G_lim|trapping', re.I)
for f in FILES:
    d = json.load(open('inputs/' + f))
    def walk(o, path):
        if isinstance(o, dict):
            for k, v in o.items():
                walk(v, path + '.' + str(k))
        elif isinstance(o, list):
            for i, v in enumerate(o):
                walk(v, path + '[%d]' % i)
        elif isinstance(o, str):
            if PAT.search(o) and 'result_expr' not in path:
                print(f, path, '::', o[:500])
    walk(d, '')
d = json.load(open('inputs/parameters.json'))
print(json.dumps(d)[:3000])
