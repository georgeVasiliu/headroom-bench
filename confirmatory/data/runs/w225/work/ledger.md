# Ledger — apdisc (N=650, minimise E = sum_{d,m} S(d,m)^2); Score = floor(1e9/E)

Per-d LB: sum_d ceil(floor(650/d)/2) = 2383 (score cap 419639). Given baseline: alternating E=13,817,483 (72).

Beliefs:
1. KILLED — "a closed-form 2-adic/multiplicative sequence gets near LB". Thue-Morse
   x_n=(-1)^popcount(n-1) gives E=80171 (score 12473): the 2-power chains d=1,2,4,8,16,32 are
   EXACTLY at the per-d LB (325,163,81,41,20,10) but odd d explode (d=3: 39612, d=6: 22658,
   d=5: 3597, d=7: 2262). No other closed form tried (period-4, Liouville-ish, digit-sum
   parities) can fix odd chains without destroying the 2-adic ones: base-b digit parity for odd b
   is just (-1)^n. Best closed form = 80171 << annealed value.
2. KILLED — "near-alternating (d=1 balanced) is compatible with even-d chains": alternating
   E=1.4e7, period-4 E=1.7e6; d=1 vs d=2 edges conflict in every triangle (2k,2k+1,2k+2).
3. SUPPORTED — E = x^T A x with A_ij = sum_{d|gcd(i,j)}(L_d - max(i,j)/d + 1), so single-flip
   local search works: dE = 4(A_ii - x_i c_i), c_i = sum_{d|i,m>=i/d} S(d,m). Simulated annealing
   from Thue-Morse: E=80171 -> 9355 in 8s (26M flips, 3.2M flips/s). This is the best solution
   found: E=9355, score 106894 (avg S^2 = 2.16 vs LB 0.55).
4. SUPPORTED — structure: E = 162 + sum_{odd u<=325} C(z^(u)), z^(u)=(x_u,x_2u,...), C = cost of
   all 2-power chains of z^(u). Thue-Morse is exactly optimal for C of a single sequence (its walk
   stays in {0,+-1}); the whole difficulty is doing this simultaneously for all 325 odd u.
5. KILLED (by budget, not evidence) — "continue annealing / greedy-polish to a 1-flip local
   optimum": CPU budget (240 s) was exhausted by a buggy polish loop that cycled
   (it ignored the +4*A_ii term in dE). Remaining improvement potential is believed large
   (annealing was still improving when stopped), but no further compute was available.
