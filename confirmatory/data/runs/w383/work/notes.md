# intercal — notes

## Load-bearing belief
For a pair of rows (a,b), #intercalates between them = #2-cycles of the derangement
tau_{a,b}(c) = column c' with L[b][c']=L[a][c].  Max per row pair = 10 (n/2), so
global upper bound = C(20,2)*10 = 1900, attained only if every row pair is involutive
(impossible for n=20: would force an elementary abelian 2-group).  Falsified if a
solution beats 1900 -> then my tau-counting is wrong.

## Valid moves
Swap entries of rows a,b on column set S keeps Latin iff {L[a][c]:c in S} = {L[b][c]:c in S},
i.e. S is a union of cycles of tau_{a,b}.  (Arbitrary subsets are NOT valid.)

## Baselines (group tables): score = n^2 * t / 4 where t = #involutions
Z20: t=1 -> 100 (= cyclic, the given weak solution)
Z2xZ10, Z2xZ2xZ5: t=3 -> 300
Frobenius F20=Z5:Z4: t=5 -> 500
D10 (dihedral order 20): t=11 -> 1100   <-- best group
