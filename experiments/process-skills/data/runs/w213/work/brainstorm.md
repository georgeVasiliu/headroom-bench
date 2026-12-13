# Brainstorm: minimize E = sum_{d,m: md<=650} S(d,m)^2

E is a quadratic form E = x^T C x with C_{ij} = sum_{d | gcd(i,j)} (floor(650/d) - max(i,j)/d + 1),
C symmetric PSD, nonneg entries, diagonal constant under flips.

Approaches considered:
1. Pure alternating sequence (current baseline): E~1.4e7, bad (d even subsequences are constant).
2. Random restarts + steepest descent (greedy single-spin flips to local optimum). Cheap, n=650, O(n) per flip.
3. Simulated annealing with incremental field updates h_k = sum_{j!=k} C_kj x_j, delta = -4 x_k h_k, O(n) per flip. Main workhorse.
4. Tabu search / Kernighan-Lin style: allow uphill flips with tabu list, aspiration criterion; strong for Ising-type.
5. Spectral/SDP initialization: take eigenvector(s) of C for smallest eigenvalues, random-hyperplane rounding, then local search. Gives diverse good starts.
6. Iterated local search: local min -> random k-flip perturbation -> local min, keep best (accept if better or slightly worse).
7. Structured constructions as seeds: x_n = (-1)^n * f(v2(n)), Liouville-like, Dirichlet-character-like; also hierarchical/recursive (block-reversal) constructions. Use as SA seeds.
8. Multi-spin moves: flip blocks of the form {j*d} along a progression, or flip the argmin over all d of "flip whole progression" moves. Since energy decomposes over d, "flip all multiples of d" or "flip a prefix of multiples of d" is a cheap structured move.
9. Large-neighbourhood: for each d, solve the optimal walk for the subsequence x_{id} exactly (O(N_d^2) DP or O(N_d) alternating pattern) while holding others fixed -> block coordinate descent per progression d. This is like a "conditional optimization" sweep; combine with SA.
10. Threshold acceptance / extremal optimization (rank spins by local field, flip worst) which is well suited for spin glasses with n=650.

Chosen plan: exact C matrix in C++, then (a) simulated annealing with incremental fields, multiple restarts and geometric cooling, (b) iterate-local-search with perturbation and (c) per-progression (d) block optimization sweeps as a polishing operator. Keep best-ever sequence on disk at all times.
