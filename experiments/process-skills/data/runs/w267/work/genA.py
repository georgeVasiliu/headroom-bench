import numpy as np, lib
A=lib.buildA()
np.save('A.npy',A)
print(A.dtype, A.min(), A.max(), A.sum())
