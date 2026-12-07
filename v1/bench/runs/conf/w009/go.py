import sys, os, subprocess, ctypes
d = os.path.dirname(os.path.abspath(__file__))
tA, tB, seed = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
stallA = int(sys.argv[4]) if len(sys.argv) > 4 else 1500
stallB = int(sys.argv[5]) if len(sys.argv) > 5 else 1500
so = os.path.join(d, 'labs.so')
if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(os.path.join(d, 'labs.c')):
    subprocess.check_call(['gcc', '-O3', '-march=native', '-shared', '-fPIC', '-o', so, os.path.join(d, 'labs.c')])
sol = os.path.join(d, 'solution.txt')
s = [1 if c == '+' else -1 for c in open(sol).read() if c in '+-']
N = len(s)
E = sum(sum(s[i] * s[i + k] for i in range(N - k)) ** 2 for k in range(1, N))
print('current E', E, flush=True)
lib = ctypes.CDLL(so)
lib.run.restype = ctypes.c_long
lib.run.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_ulonglong, ctypes.c_long, ctypes.c_char_p, ctypes.c_int, ctypes.c_int]
print('final', lib.run(tA, tB, seed, E, sol.encode(), stallA, stallB))
