import os, json
PATS = ['273.15', '273.16', 'S073', 'phidot']
for pat in PATS:
    print('=========', pat)
    for f in sorted(os.listdir('inputs')):
        txt = open(os.path.join('inputs', f)).read()
        n = txt.count(pat)
        if n:
            print(f, n)
            j = txt.find(pat)
            print('   ', txt[max(0, j-300):j+300].replace('\n', ' '))
