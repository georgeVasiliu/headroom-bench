# apdisc (N=650, minimise E = sum_{d,m} S(d,m)^2) — approaches

Reformulation used everywhere: E = sum_{i,j<=N} W_ij x_i x_j with
W_ij = sum_{d | gcd(i,j)} (M_d - max(i/d, j/d) + 1),  M_d = floor(N/d).
So E is a dense QUBO on 650 binary (+-1) variables; score = 1e9/E.

Lower bound: S(d,m) == m (mod 2) so every odd m forces S^2>=1 -> E >= 2383.
Single-chain minimum is ~M/2 (alternating), unreachable for all d simultaneously
(x_n alternating makes x_{2n} constant => catastrophic).

1. **Simulated annealing on the QUBO.** Dense W (650x650 int32) + local fields h_k;
   flip k: delta = -4 x_k h_k, then h_j += -2 x_k W_kj (O(N) per flip, ~1e8 flips
   in a couple of minutes in C). Metropolis with reheats, keep best. **Chosen.**
2. **Steepest descent / coordinate descent with random restarts and tabu list.**
   Cheap, used as the polishing step after annealing (T->0 sweeps).
3. **Rotation (Sturmian) sequences** x_n = sign(sin 2*pi*alpha*n). For any irrational
   alpha every divisor-chain is again a rotation sequence, so all chains are
   low-discrepancy: measured E=24535 for the best alpha found (vs 80171 Thue-Morse,
   ~100k random). Great initialisation / good basin.
4. **Completely multiplicative x** (f(d*i)=f(d)f(i)): then S(d,m)=f(d)S_f(m) and
   E = sum_m floor(N/m) S_f(m)^2, depending only on partial sums of f. Liouville
   gives 148043 (its partial sums reach 24, too big); search over prime signs.
   Good structural insight, mediocre score.
5. **Thue-Morse / Rudin-Shapiro / paperfolding** starts: TM gives 325 on d=1 and all
   even d but 39612 on d=3 -> needs repair; useful as an SA start.
6. **Greedy sequential construction**: process n=1..N, choose x_n to minimise the
   terms S(d,n/d)^2 finalised by x_n (d|n). Fast, decent start.
7. **Large-neighbourhood search: flip a whole interval [a,b] optimally** (exact DP
   over the 2^(b-a) patterns is too big, but exact for short blocks, and the
   change of E for a block is a small QUBO) -> interval/block moves inside SA.
8. **Spectral / SDP relaxation** (Goemans-Williamson on W), round + local search.
   Overkill but a fallback if SA stalls.
9. **Periodic sequences mod p**: impossible to be good — for d multiple of p the
   chain is constant, cost ~M^3/3. Rules out all periodic constructions.
10. **Beam search / DP over the vector of running chain-sums** (state = current
    S(d, .) for active chains, pruned). Exponential state, but beam search over
    x_1..x_650 with the partial energy is a plausible alternative optimiser.
11. **Genetic algorithm / path relinking** between good SA solutions (cheap extra
    diversification if SA plateaus).
12. **Multiplicative-with-tuned-prime-signs beam search**: choose f(p) for primes
    in increasing order to keep S_f small (weights floor(N/m) are front-loaded),
    then break multiplicativity with SA. 

Chosen plan: (3) grid search over alpha -> best rotation sequence, then (1)+(2)+(7)
annealing with dense W, saving every improvement to disk.
