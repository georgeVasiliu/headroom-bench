# Brainstorm: low-autocorrelation binary sequence, N=178 (LABS)

1. Memetic algorithm with tabu-search local improver (Gallardo/Cotta/Fernandez MA_TS), O(N) incremental flip evaluation, vectorised in numpy.
2. Self-avoiding-walk stochastic search (lssOrel style) with a hash of visited sequences.
3. Rotated Legendre sequence of prime 179/181, truncated/appended (Jedwab-Katz-Schmidt, F~6.34), used directly.
4. Legendre/appended-rotated construction as seed, then steepest descent / tabu polish.
5. Simulated annealing on single-bit flips with incremental energy update.
6. Skew-symmetric restriction (only odd N) -> build for 177 or 179 then add/drop one bit and repair.
7. Rudin-Shapiro / Golay-pair derived sequences (F~3) as seeds - weak.
8. Periodic construction: m-sequences / Jacobi (twin-prime) sequences rotated, then truncated.
9. Kernighan-Lin style variable-depth flip chains (multi-bit moves) with best-prefix acceptance.
10. Branch-and-bound from both ends (exact) - infeasible at N=178, but usable to optimise the outer bits with the middle fixed.

Pick: 1 (MA + tabu search), the best documented method for this size per unit of compute; numpy
matrix T[j,k]=a_j(a_{j+k}+a_{j-k}) gives all 178 flip energies in one matvec. Population is persisted
so the budget can be spent across several runs. Legendre seeds (3/4) can be injected into the population.
