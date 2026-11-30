import os, re
files = sorted(f for f in os.listdir('inputs'))
for f in files:
    t = open(os.path.join('inputs', f)).read()
    for key in ['S136', 'S138', 'S134', 'S137']:
        for m in re.finditer(key, t):
            print(f, key, '...', t[max(0, m.start()-150):m.end()+250].replace('\n', ' '))
            print('---')
