import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from result import RESULT, EQ
print(RESULT)
for i, e in enumerate(EQ):
    print(i + 1, e[:60])
