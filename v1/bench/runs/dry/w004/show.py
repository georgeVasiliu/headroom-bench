import sys, os
H = os.path.dirname(os.path.abspath(__file__))
S = set(tuple(map(int, l.split())) for l in open(os.path.join(H, sys.argv[1] if len(sys.argv) > 1 else 'solution.txt')) if l.strip())
for x in range(23):
    print(''.join('#' if (x, y) in S else '.' for y in range(23)), sum((x, y) in S for y in range(23)))
print(len(S))
