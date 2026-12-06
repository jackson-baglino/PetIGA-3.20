import os
for root, dirs, files in os.walk('.'):
    if '.git' in root:
        continue
    for f in files:
        p = os.path.join(root, f)
        print(p, os.path.getsize(p))
