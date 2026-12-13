# apdisc: 10 approaches

Problem: N=650, x in {+-1}^650, E = sum_{d=1..N} sum_{m=1..floor(N/d)} S(d,m)^2, minimize E.
Trivial per-d parity bound: each S(d,m) with m odd is odd, so sum_m S^2 >= ceil(L_d/2);
summing gives LB = 2383. (Score ceiling ~419639.)

1. **Direct local search on E with O(N) incremental update.** Rewrite E = x^T C x with
   C(i,j) = sum_{d | gcd(i,j)} (floor(N/d) - max(i,j)/d + 1). Maintain g = C x; flip of k
   has delta E = -4 x_k (g_k - C(k,k) x_k) in O(1), and g update is O(N). Simple, exact.

2. **Simulated annealing** on the same incremental representation (random single flips,
   Metropolis). Cheap per step (O(N) = 650), so millions of steps in seconds.

3. **Iterated local search / tabu search**: best-improvement descent + random k-flip
   perturbation, restart from best. Usually beats plain SA on quadratic binary forms.

4. **Per-d suffix-sum incremental scheme**: maintain S(d,.) and suffix sums T(d,p) for each d;
   delta E = sum_{d|k} [2*delta*T(d,p) + (L-p+1)delta^2]. Only d(k) ~ 10 divisors, but the
   array update for m>=p is O(N/d) per divisor -> average ~1e5/flip. Rejected vs (1).

5. **Spectral / eigenvector rounding**: minimize x^T C x over the hypercube by taking the
   smallest eigenvector of C and random hyperplane rounding + local repair. C is dense but
   650x650 power iteration is fine. Gives good starting points.

6. **Structured algebraic constructions**: Thue-Morse / Rudin-Shapiro / paperfolding / Legendre
   symbol, or x_n = (-1)^n * y_n with y multiplicative. Cheap to test, unlikely to reach LB,
   but good seeds for (3).

7. **Alternating blocks / "d-th subsequence balanced" DP**: for each d, sequence of multiples
   should alternate; these constraints conflict, but a greedy lexicographic construction
   (set x_k to keep the largest-d subsequences balanced, e.g. minimize partial sums weighted)
   gives a decent start.

8. **Continuous relaxation + thresholding**: solve the trust-region eigenproblem on the sphere
   then round; combine with (3).

9. **Large-neighbourhood search over affine patterns**: consider x_n = f(n mod p) or
   x_n = (-1)^n * f(n mod p) and optimize f by exhaustive/DP for small p; then refine by (3).

10. **Genetic algorithm / crossover of low-energy sequences** with (1) as repair operator.

Chosen plan: (1)+(2)+(3): one C program with the C-matrix incremental machinery, multi-start
greedy descent, simulated annealing with reheats, iterated local search with perturbations of
increasing strength; keep global best on disk continuously.
