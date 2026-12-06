import os
for root, dirs, files in os.walk('inputs'):
    for f in sorted(files):
        p = os.path.join(root, f)
        print(p, os.path.getsize(p))
for root, dirs, files in os.walk('.'):
    if 'inputs' in root: continue
    for f in files:
        print('WS', os.path.join(root, f))
