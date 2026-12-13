# apdisc: minimising E = sum_{d,m} S(d,m)^2 over x in {+-1}^650

## 10 approaches considered

1. **Alternating sequence.** x = +-+-+-... Kills d=1 (E_1=325) but every even d
   becomes constant, so E ~ 1.4e7. Rejected.
2. **Random / greedy ±1.** Typical E ~ 1e5 (random walk partial sums ~ N^2/6).
   Baseline only (measured ~97k-288k).
3. **Period-doubling x_n=(-1)^{v_2(n)}.** Even d alternate, but odd d give
   period-doubling partial sums; E ~ 1.2e7. Rejected.
4. **Classical low-discrepancy sequences** (Thue-Morse, Rudin-Shapiro, Legendre
   symbol mod p). TM gave 80k, RS 613k, Legendre_p 100k-5M. Good but not best.
5. **Liouville / Möbius-like completely multiplicative ±1 functions.** Because
   f(kd)=f(k)f(d), every progression is a scaled copy of the prefix, so all 4321
   constraints become one condition. Direct test: 148k. Basis of the winner.
6. **Optimise the completely multiplicative family (prime signs).**
   KEY IDENTITY: for completely multiplicative f, S(d,m)=f(d)F(m) with
   F(m)=sum_{k<=m} f(k), hence E = sum_{m=1}^{650} floor(650/m) F(m)^2 -- a
   118-variable (prime sign) problem. Greedy over primes then local search:
   9751. Annealing over prime signs: 6571. **CHOSEN PATH.**
7. **Algebraic move deltas.** For a set S of flipped primes,
   newF(m)=F(m)-2*sum_{j in S}D_j(m) where D_j(m)=sum_{n<=m, v_j(n) odd} f(n).
   With A_j=sum w F D_j, B_j=sum w D_j^2, G_jk=sum w D_j D_k, the exact energy
   change of any |S|<=4 move is -4*sumA + 4*(sumB + 2*sumG): O(1) per move.
   This made exhaustive 1/2/3/4-flip descent cheap -> 4211. (Winning method.)
8. **Iterated local search / large kicks / random restarts** on top of 7 to
   escape the basin of 4211 (411 + 1032 further descents, no improvement).
9. **General ±1 local search (any single bit flip, incremental S-table
   updates).** Used to test whether multiplicativity is restrictive; 3M-flip
   annealing from 4211 never improved it -> the multiplicative optimum is also
   a strong optimum of the full space.
10. **Relaxed families not pursued for lack of budget:** multiplicative with free
    prime-power values (f(p^2) = -1 allowed), 2-automatic sequences, and
    pair-alternating x_{2j}=-x_{2j-1} recursion (which reduces even-d energy to
    the level-down problem but ruins odd d).

## Lower bounds (for reference)
Every pair with odd m has S odd hence |S|>=1, so E >= sum_{m odd} floor(650/m)
= 2383 (score <= 419k). The winner has E=4211, dominated by the forced m=1 term
(650), the odd-m floor (~1700) and the unavoidable even-m excursions
(F(8)=-2 -> 324, F(16)=2 -> 160, F(26)=2 -> 100, ...).

## Result
Completely multiplicative f (prime signs), iterated 1-4 flip descent:
E = 4211, SCORE = 237473.
