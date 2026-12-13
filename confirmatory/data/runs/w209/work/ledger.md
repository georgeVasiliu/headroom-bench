# Ledger — intercal (order 20, max intercalates)

Facts: I = sum over row pairs of #2-cycles(tau_{r1,r2}) where tau maps symbol-in-row-r1 -> symbol-in-row-r2 same column.
Upper bound: each row pair <= n/2 = 10, so I <= 1900. Similarly via column pairs / symbol pairs.

B1. Group tables are the best structured source; dihedral D_10 gives 11 involutions -> 11*100 = 1100. (open: is it beatable?)
B2. Non-group Latin squares can beat the best group table for even orders (test n=6: S_3=27, n=10: D_5=150, n=12: D_6=252). (open)
B3. Simulated annealing with cycle-switch moves can reach/beat group tables at n<=12 in seconds. (open)
B4. A clique argument shows rows pairwise at i=10 form a graph with clique number <= 4 (since 8 does not divide 20), so the "all-pairs-crossing" ideal (1900) is unreachable; max likely well below. (supported by theory)
B5. Loops of order 20 with many order-2 elements (e.g. 15) could beat 1100. (open)
