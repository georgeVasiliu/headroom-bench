# Brainstorm: minimize E = sum_{d,m} S(d,m)^2 over x in {+-1}^650

Lower bound: every S(d,m) has parity m, so odd m gives S^2>=1. #{(d,m): m odd} = 2383.
So E >= 2383, score <= 419639. Realistic target E ~ 3000-8000.

Key reformulation: E(x) = x^T Q x with Q_{ij} = sum_{d | gcd(i,j)} #{m : max(i,j) <= m d <= N}
(symmetric PSD, positive definite because d=1 forces prefix sums 0). Binary quadratic
optimisation; gradient g = Qx maintained in O(N) per flip, exact integer arithmetic.

Approaches:
1. Simulated annealing on single flips with exact incremental E (Q form, int64). Random restarts,
   geometric cooling, reheats. Cheap: 650 int ops per flip.
2. Iterated local search / threshold accepting: 1-opt to local min, then perturb k random spins.
3. Tabu search with aspiration (classic for QUBO/MaxCut-like problems).
4. Structured seeds: fully multiplicative x (x_ab = x_a x_b) makes S(d,m)=x_d*P(m), so
   E = sum_d sum_{m<=N/d} P(m)^2 -> needs a "flat" base sequence; alternating has P in {0,1}
   but is not multiplicative for even d. Try Legendre/Liouville/Thue-Morse seeds + SA.
5. Two-flip / k-flip moves (delta O(1) via g) to escape 1-flip local optima.
6. Real relaxation: smallest eigenvector of Q (power iteration on cI-Q), then random rounding
   to +-1, then SA. Gives good starting basins.
7. Greedy sequential construction: set x_1..x_N one at a time (or in a doubling order) choosing
   the sign minimizing the resulting partial energy; order matters (use n in order of divisors).
8. Divide and conquer / block construction: N=650; pick x on blocks so that each progression's
   walk is balanced, e.g. recursively choose x_{2k}, x_{2k+1} to cancel.
9. Large-neighbourhood search: freeze a subset, solve small subproblem exactly by DP/brute force
   over a window of ~20 consecutive positions (cost of window depends on divisors), accept if
   energy improves.
10. Genetic / population annealing over +-1 vectors with crossover + 1-opt polishing.

Plan: pursue (1)+(2)+(5)+(6) in C (fast, exact), keeping best-so-far in a file. Fall back to
structurally seeded SA if plain SA plateaus.
