# apdisc: minimize E = sum_{d,m: md<=650} S(d,m)^2, S(d,m)=x_d+...+x_{md}

E is a quadratic form x^T Q x, Q_{nn'} = sum_{d | gcd(n,n')} (floor(650/d) - max(n,n')/d + 1).
Only 650 binary variables -> exact quadratic 0/1 optimization (QUBO-like).

Approaches considered:

1. Random / structured seeds only (alternating, Thue-Morse, v2, Liouville).
   alt=1.38e7, ThueMorse=1.15e6, Liouville=1.48e5, v2=1.23e7, random~1e5..1e6.
   Baseline only, far from good.

2. Local search / simulated annealing on the QUBO with incremental gradient g=Qx.
   Delta for a flip is O(1) (-4 x_n g_n + 4 Q_nn), gradient update O(N). Cheap.

3. Tabu search (best-improvement over all 650 deltas each step, tenure list,
   aspiration). Classic best method for QUBO at this size. Cost O(N)/step.

4. Iterated local search: descend to local optimum, kick (flip k random vars),
   re-descend, keep best. Simple, robust, many restarts.

5. Spectral/SDP-ish: continuous min eigenvector of Q (lambda_min=1.5009, so
   continuous bound 650*lambda=976) then randomized rounding + descent.
   Bound is weak but the eigenvector gives a good starting point.

6. Greedy online construction: set x_n one at a time to minimize partial energy
   (coordinate sweep), then improve by local search.

7. Number-theoretic constructions: Legendre-symbol / quadratic-residue sequences,
   x_n = (-1)^{Omega(n)} Liouville, Rudin-Shapiro, paperfolding; these give
   low discrepancy for many APs. Use as seeds for local search.

8. Exact combinatorial lower bound analysis: per-AP min energy is ceil(N_d/2),
   sum = 2383, unreachable; tension between d=1 alternation and d=2. Use bound
   to know when to stop.

9. Large-neighbourhood search: moves that flip x_n together with x_{2n},x_{3n}
   (blocks aligned with the AP structure) - captures correlated improvements.

10. Multistart population method: keep a pool of best solutions, crossover
    (agree on common bits, random elsewhere) + descent (memetic algorithm).

Chosen plan: build Q exactly, then (3) tabu search + (4) iterated local search
+ (5) spectral seeds + (2) SA, in C for speed, saving the best sequence to disk
continuously. Verify with verify.py.
