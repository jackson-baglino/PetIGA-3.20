import os
for r, d, f in os.walk('.'):
    if '.git' in r:
        continue
    for x in f:
        p = os.path.join(r, x)
        print(p, os.path.getsize(p))
