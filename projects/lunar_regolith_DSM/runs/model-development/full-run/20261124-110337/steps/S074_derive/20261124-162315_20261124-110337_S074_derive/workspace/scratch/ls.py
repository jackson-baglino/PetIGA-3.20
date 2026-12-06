import os
for r, d, f in os.walk('inputs'):
    for x in f:
        p = os.path.join(r, x)
        print(p, os.path.getsize(p))
