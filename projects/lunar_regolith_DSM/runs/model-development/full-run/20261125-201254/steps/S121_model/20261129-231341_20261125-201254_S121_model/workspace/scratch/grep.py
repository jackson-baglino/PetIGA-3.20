import os, re
for f in sorted(os.listdir('inputs')):
    txt = open(os.path.join('inputs', f)).read()
    for m in re.finditer(r'S119|90-degree|90 degree|90\^\\circ|contact.line', txt):
        s = max(0, m.start()-150); e = m.end()+150
        print(f, '::', txt[s:e].replace('\n', ' '))
        print('---')
