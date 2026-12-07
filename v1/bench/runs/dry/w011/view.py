import sys, os
N = 23
HERE = os.path.dirname(os.path.abspath(__file__))
S = set()
for ln in open(os.path.join(HERE, sys.argv[1])):
    t = ln.split()
    if t:
        S.add((int(t[0]), int(t[1])))
print(len(S))
for x in range(N):
    print(''.join('#' if (x, y) in S else '.' for y in range(N)), sum((x, y) in S for y in range(N)))
print('cols', [sum((x, y) in S for x in range(N)) for y in range(N)])
cls = {}
for (x, y) in S:
    cls[(x % 3, y % 3)] = cls.get((x % 3, y % 3), 0) + 1
print('mod3', sorted(cls.items()))
