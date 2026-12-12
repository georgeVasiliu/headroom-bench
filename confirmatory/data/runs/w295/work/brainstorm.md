# apdisc: minimise E = sum_{d,m: md<=650} S(d,m)^2 over x in {+-1}^650

Key reformulation: E = x^T K x where
K(i,j) = sum_{d | gcd(i,j)} #{m : max(i,j)/d <= m <= 650/d}
(a PSD matrix, rank = 4321 = number of squares). Flipping x_i changes E by
delta = -2 x_i g_i + 2 K(i,i), g = K x.  So O(N) per flip -> millions of flips per second in C.

Ten approaches:
1. Random search baseline (E ~ 350k, dominated by d=1 term).
2. Plain constructions: alternating, ++-- (period 4), Thue-Morse, Rudin-Shapiro, period-p patterns.
   (Alternating kills d=1 (325) but blows up d=2; ++-- is flat for d=1,2,3 but blows up d=4.)
3. Greedy single-flip steepest descent with many random restarts (fast, gets local opt).
4. Simulated annealing / threshold accepting on the quadratic form with incremental g (main plan).
5. Spectral relaxation: min-eigenvector of K, random hyperplane rounding, then descent.
6. Multi-scale / hierarchical construction: choose x by v_2 structure or by recursive block signs.
7. Tabu search with aspiration + diversification on flips.
8. Large-neighbourhood moves: flip random subsets/blocks/pairs, accept if delta<0, then polish.
9. Memetic / population: keep pool of local optima, crossover (block exchange) + descent.
10. Exact-ish dynamic programming over blocks using the d|n decomposition E = sum_n sum_{d|n} (sum_{j<=n,d|j} x_j)^2.

Chosen: (4) C simulated annealing with incremental gradient, warm-started from the best of (2)/(3),
plus periodic steepest-descent polish and reheats; verify with verify.py.
