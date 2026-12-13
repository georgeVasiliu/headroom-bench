import numpy as np
H = np.array([[1]])
for _ in range(3): H = np.block([[H,H],[H,-H]])
print(H.diagonal())
A = H[:7,:7]; w = H[:7,7]
print("A2 ok:", np.all(A@A + np.outer(w,w) == 8*np.eye(7)), "Aw:", A@w)
M = A - np.eye(7)
print("det:", round(np.linalg.det(M),6))
print("eigs A:", np.linalg.eigvalsh(A))
