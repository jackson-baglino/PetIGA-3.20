import os
for root, dirs, files in os.walk('inputs'):
    for f in files:
        p = os.path.join(root, f)
        print(p, os.path.getsize(p))
for root, dirs, files in os.walk('.'):
    if root.startswith('./inputs'):
        continue
    for f in files:
        print(os.path.join(root, f))
