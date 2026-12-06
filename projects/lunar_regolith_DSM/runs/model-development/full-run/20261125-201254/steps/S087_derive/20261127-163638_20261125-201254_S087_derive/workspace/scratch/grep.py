import json, sys, re
pats = open('scratch/pats.txt').read().strip().split('\n')
files = ['S046', 'S047', 'S048', 'S049', 'S050', 'S071']
if len(sys.argv) > 1:
    files = sys.argv[1].split(',')
for f in files:
    d = json.load(open('inputs/' + f + '_answer.json'))
    def walk(o, path):
        if isinstance(o, dict):
            for k, v in o.items():
                walk(v, path + '.' + k)
        elif isinstance(o, list):
            for i, v in enumerate(o):
                walk(v, path + '[%d]' % i)
        elif isinstance(o, str):
            for p in pats:
                if p in o:
                    if len(o) > 1500:
                        for m in re.finditer(re.escape(p), o):
                            print(f, path, '...', o[max(0, m.start()-300):m.end()+300].replace('\n', ' '))
                    else:
                        print(f, path, ':', o)
                    print('---')
                    break
    walk(d, '')
