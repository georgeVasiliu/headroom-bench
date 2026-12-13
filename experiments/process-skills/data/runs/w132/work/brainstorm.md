# Brainstorm: minimize E = sum_{d,m, md<=650} (x_d+...+x_{md})^2

Reformulations
- E = x^T A x with A PSD integer symmetric 650x650, A[(i-1)d,(j-1)d] += (n_d - max(i,j) + 1), n_d=floor(650/d).
- Flip delta: flipping x_k changes E by  -4 x_k (Ax)_k + 4 A_kk, and Ax updates by -2 x_k A[:,k].
  => O(N) per flip incremental evaluation. Cheap, exact.

Ten approaches
1. Random + greedy steepest descent (single-flip) from many starts; keep best.
2. Simulated annealing on single flips with O(N) delta updates (numpy or C), long runs, restarts.
3. Iterated local search / tabu search with kicks (flip a random block of k bits).
4. Structured construction: completely multiplicative x (x_{di}=x_d x_i). Then P_d(m)=x_d P_1(m) and
   E = sum_j floor(650/j) P_1(j)^2, so only need a completely multiplicative +-1 function (Liouville-like,
   with primes weighted to make the weighted Mertens sums small). Solve by annealing over prime signs (168 primes).
5. Analytic-number-theory candidates: Liouville lambda(n), Thue-Morse, Möbius-like, x_n = chi(n) Dirichlet
   character mod small q, "Rudin-Shapiro"-like, greedy multiplicative: choose x_p one prime at a time.
6. Semidefinite / spectral: compute lambda_min(A) to get relaxation lower bound 650*lambda_min; use the
   bottom eigenvectors to round (sign of a random combination of low eigenvectors) then local search.
7. Two-block / coordinate-group descent: optimize subsequences on multiples of small d jointly, block moves
   (flip a whole residue class), pairwise flips (2-opt: flip i and j simultaneously).
8. Reformulate per-d as path energies: for fixed d minimize sum of squared prefix sums (alternating pattern)
   and combine hierarchically d=1,2,3,... greedily (set x on multiples of d to balance while respecting
   already-fixed smaller d).
9. Genetic / crossover: population of good sequences, crossover of "prefix of one + suffix of other", mutation.
10. Lagrangian / dual: minimize x^T A x + lambda*(sum x_i)^2 style relaxations; or continuous relaxation with
    x in [-1,1]^n by projected gradient (fast), then round + local search (good warm start).

Chosen plan: get a strong exact incremental evaluator, compute the spectral lower bound for context, then run
C-based simulated annealing / tabu with kicks from several structured warm starts (Liouville, multiplicative
annealing, alternating, eigenvector rounding). Save best to disk continuously.
