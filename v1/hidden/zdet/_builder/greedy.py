# greedy: steepest ascent of single flips from a fixed sign pattern
# (J - I itself is a fixed point of single flips, so start from the fixed pattern
# M[i][j] = -1 if (i*i + 2*j) % 5 < 2 else +1, zero diagonal)
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from common import *
M = np.array([[0.0 if i == j else (-1.0 if (i * i + 2 * j) % 5 < 2 else 1.0) for j in range(N)] for i in range(N)])
print('start det ~ %.6g' % np.exp(logdet(M)))
ascend(M); print("greedy logdet", logdet(M), "det ~ %.6g" % np.exp(logdet(M)))
write(M, os.path.join(os.path.dirname(__file__), 'greedy.txt'))
