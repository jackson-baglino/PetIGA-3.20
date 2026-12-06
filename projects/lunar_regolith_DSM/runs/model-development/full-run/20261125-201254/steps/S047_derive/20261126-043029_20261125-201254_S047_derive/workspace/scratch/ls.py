import os
for root, dirs, files in os.walk("inputs"):
    for f in files:
        p = os.path.join(root, f)
        print(p, os.path.getsize(p))
for f in os.listdir("."):
    print("top:", f)
