import os, re
pats = ['phase_lo', 'phase_hi', 'test_range', 'range', 'clip', 'clamp', 'S019', 'S017', 'S018', 'lo', 'bound']
for f in sorted(os.listdir('inputs')):
    txt = open(os.path.join('inputs', f)).read()
    for p in ['phase_lo', 'phase_hi', 'test_range', 'clip', 'clamp', 'S017', 'S018', 'S019', 'solver', 'undershoot', 'overshoot']:
        for m in re.finditer(p, txt):
            s = max(0, m.start()-200); e = min(len(txt), m.end()+200)
            print(f'--- {f} [{p}] ...{txt[s:e]}...')
