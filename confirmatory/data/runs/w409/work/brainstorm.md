# Brainstorm: minimize E = sum_{d,m} S(d,m)^2 over x in {+-1}^650

Key reformulation: E = x^T M x where
M_{i,j} = sum_{d | gcd(i,j)} (floor(650/d) - max(i,j)/d + 1),
M is PSD (sum of rank-one-ish PSD blocks), trace(M) = sum_{d,m} m ~ 347k (= E of a random
sequence in expectation). Score = 1e9 // E, so we want E far below ~347,500.

1. Random / trivial baseline. E ~ 347.5k, score ~2878. Just a floor.
2. Greedy single-flip descent (steepest or first-improvement) from random start. Delta of a flip
   is cheap: only (d,m) pairs covering the index change; cost ~ #covering pairs (~535) per
   neighbour, or compute all 650 deltas at once in O(N log N) ~ 9k ops.
3. Simulated annealing on single-bit flips, many restarts, geometric cooling. Cheap per move in C.
4. Tabu search / iterated local search with random perturbation kicks (flip k random bits).
5. Spectral seed: compute the smallest eigenvector v of M (power iteration on (cI - M)), then
   x = sign(v) as a start for local search; also gives lower bound E >= 650*lambda_min.
6. Structured seeds: Thue-Morse (parity of popcount), Rudin-Shapiro, Legendre symbol
   (quadratic residues mod p, p prime near 650), Beatty/Sturmian sequences with irrational alpha,
   Liouville, plus their variants; then local search from each.
7. Multiplicative / CRT-block construction: choose x on a block of size L and repeat with
   sign flips per block (like x_{aL+b} = eps_a * y_b) so that all d > L behave nicely; tune
   eps by local search on the coarse level (hierarchical search, coarse-to-fine).
8. Two-scale alternating: x_n = a_n * b_{floor(n/k)} etc.  Test many (period, block) combos.
9. Semidefinite / eigenvector rounding with Goemans-Williamson-style random hyperplane rounding
   of the top eigenvectors of (cI - M) -> many candidate sign vectors, each polished by descent.
10. Large-neighbourhood moves: flip all bits whose index is divisible by d (for each d), or flip a
    suffix-arithmetic-progression block, accept if improving; combine with 2,3.
11. (extra) Scale/shift trick: since only gcd structure matters, also try x_n = f(n) for f a
    character mod q composed with a random/optimized sequence; test q up to ~50.
12. (extra) Exhaustive small-case study (N small) to learn structure of optima, then extrapolate.

Chosen plan: combine 5+6 for seeds, then 2+3+4+10 (annealing / iterated local search in C with
incremental delta evaluation) for polishing, keeping the best file on disk. Also compute
lambda_min*650 as a lower bound to know how much room is left.
