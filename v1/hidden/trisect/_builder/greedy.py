# row-major greedy scan
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from common import *
S = set()
for a in range(N):
    for b in range(N):
        if ok_add((a, b), S): S.add((a, b))
print("greedy", len(S)); write(S, os.path.join(os.path.dirname(__file__), 'greedy.txt'))
