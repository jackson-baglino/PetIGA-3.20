import json, sys, re
KEYS = ['c_ang', 'ell_thin', 'ell_leak', 'C_ang', 'ell_{thin}', 'ell_{leak}', 'c_{ang}']
FILES = ['S048', 'S049', 'S071', 'S078', 'S085']


def run(keys, files, show_re=True):
    for f in files:
        d = json.load(open('inputs/%s_answer.json' % f))
        print('=====', f, 'status', d.get('status'))
        re_ = d.get('result_expr', '')
        if show_re:
            for k in keys:
                for m in re.finditer(re.escape(k), re_):
                    s = max(0, m.start() - 150); e = min(len(re_), m.end() + 250)
                    print('[RE]', k, '...', re_[s:e])
        for st in d.get('steps', []):
            txt = json.dumps(st)
            if any(k in txt for k in keys):
                print('[STEP]', st['id'], st['title'])
                print('  why:', st['why'])
                print('  op:', st['operation'])
                print('  latex:', st['latex'])
                print('  check:', st['check'])
        for s in d.get('symbols', []):
            txt = json.dumps(s)
            if any(k in txt for k in keys):
                print('[SYM]', s)
        for q in d.get('questions', []):
            txt = json.dumps(q)
            if any(k in txt for k in keys):
                print('[Q]', q)
        for a in d.get('assumptions_used', []):
            if any(k in a for k in keys):
                print('[A]', a)


if __name__ == '__main__':
    run(KEYS, FILES)
