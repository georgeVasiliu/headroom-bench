# Brainstorm: minimise E = sum_{k=1}^{177} C_k^2 for a binary sequence of length 178

Score = floor(15842000000 / E).  All-plus baseline: E = sum m^2 = 1885109 -> score ~8403.
Realistic target E ~ 1650-1750 -> score ~9.0-9.6 million.

1. **Random restarts + steepest descent** (classic LABS local search). Flip-one-bit
   neighbourhood, O(N) delta per flip, O(N^2) per step. Simple, decent.
2. **Tabu search** (robust tabu search, as in lssOrel / Halim et al.) with aspiration +
   frequency memory. State of the art for LABS, easy to implement, good anytime behaviour.
3. **Skew-symmetric restriction.** For N=178=2*89 (N = 2 mod 4) skew-symmetric sequences
   (a_{m+i} = (-1)^i a_{m+1-i}) have C_k = 0 for all odd k, and the best known LABS of such
   lengths are essentially always skew-symmetric. Search space halves (2^89), and the
   objective is a sum of only 88 squares -> much better search dynamics.
4. **Memetic / evolutionary algorithm** (population + local search + crossover on skew
   halves). Strong but expensive to tune in the budget.
5. **Simulated annealing** with geometric cooling; easy, usually weaker than tabu here.
6. **Iterated local search / large-neighbourhood perturbation** of the best solution
   (kick k bits, re-descend). Cheap, good anytime, complements tabu.
7. **Constructive starts: Legendre/Jacobi/rotated-Legendre sequences** for p=89 or N=178,
   plus Rudin-Shapiro, m-sequences, and Barker-derived; use as seeds for local search.
8. **Spectral / Fourier reformulation**: E = (1/2N) sum |A(w)|^4 - N^2 ... work in Fourier
   domain, do bit-flip updates on the power spectrum. Interesting but same complexity.
9. **Exhaustive/DP on the skew half** - impossible (2^89), but a partial branch and bound
   on the first few bits combined with local search on the rest is possible.
10. **QUBO / simulated quantum annealing style** or SAT-based optimisation of the
    correlation-energy with cutting planes - heavy machinery, unlikely to beat 2+3.

**Chosen plan:** Implement (2)+(3)+(6)+(7) in C: robust tabu search with incremental
O(N) flip updates, run both in the full 178-bit space and in the 89-bit skew-symmetric
space, seeded from random and from Legendre-type constructions, with periodic kicks of the
incumbent. Checkpoint the best sequence to disk continuously.
