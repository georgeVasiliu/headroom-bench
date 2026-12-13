# Brainstorm: minimise E = sum_{d,m: md<=650} S(d,m)^2 over x in {+-1}^650

Key structure: E = x^T A x with A_ij = sum_{d | gcd(i,j)} (floor(N/d) - max(i,j)/d + 1).
Contribution profile: the d=1 term (a plain random-walk sum of squares, ~N^2/2 = 211k for random)
dominates, then d=2 (~53k), d=3 ... So a random sequence gives E ~ 3.5e5 (score ~2850) and the
supplied alternating sequence is *bad* (1.4e7) because x_{jd} is correlated in d.
Goal: a sequence that is balanced along multiples of every d.

Ten approaches:
1. Simulated annealing on single +-1 flips with exact incremental E (only d | i are affected,
   ~1000 ops/flip). Multiple restarts, geometric cooling, exact int64 energy.
2. Basin hopping / iterated local search: descend to local optimum, kick k random spins,
   re-descend, keep best. Very cheap in C, good for this kind of quadratic form.
3. Threshold accepting / tabu search with a fixed tolerance schedule (often beats SA on
   quadratic binary problems).
4. Structured analytic candidates: Thue-Morse, Rudin-Shapiro, Liouville lambda(n) (completely
   multiplicative -> x_{jd} = lambda(d)lambda(j), so S(d,m) = lambda(d) L_m, E = sum_d sum_{m<=M_d} L_m^2),
   Legendre/quadratic characters, paperfolding.
5. Sturmian / Beatty sequences x_i = (-1)^{floor(i*alpha)} or sign(sin(2 pi i alpha)): these are
   "balanced" words; along multiples of d one gets (-1)^{floor(j*d*alpha)}, again balanced if the
   partial sums of (-1)^{floor(j theta)} are bounded. Search over alpha.
6. Block/palindromic construction: build x as a recursively defined word (e.g. morphic words) and
   search the morphism space by hand/annealing on a short seed.
7. Semidefinite / spectral relaxation: minimise x^T A x with x in {+-1}; take the bottom
   eigenvector of A (or of A shifted) and round + local search. Gives a strong starting point and
   a lower bound estimate via lambda_min * N.
8. Two-flip (swap) and block-flip moves inside SA to escape single-flip local optima.
9. Lagrangian / "smoothing" relaxation: solve min over x in [-1,1]^N of x^T A x (a trust-region /
   power-iteration on the negative eigenvalues) then randomise+round+descend repeatedly.
10. Exploit exact symmetries/constraints: fix x_1 = +1 (global sign flip), consider only primes'
    multiples constraints; greedy construction left to right minimising partial energy.

Plan: run 4 and 5 as cheap Python probes for a good starting point, then implement 1+2+3 in C
(exact incremental energy, saves best to disk continuously) as the main workhorse, seeded by the
best structured candidate. Also try 7 (power iteration on -A) for a seed.
