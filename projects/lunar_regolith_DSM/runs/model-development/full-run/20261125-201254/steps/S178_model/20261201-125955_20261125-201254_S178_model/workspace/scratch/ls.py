import os
for root, dirs, files in os.walk("inputs"):
    for f in sorted(files):
        p = os.path.join(root, f)
        print(p, os.path.getsize(p))
