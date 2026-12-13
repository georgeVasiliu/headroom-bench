# Ledger (apdisc)

1. "E is a quadratic form x^T C x with C_{ij}=sum_{d|gcd(i,j)}(floor(650/d)-max(i,j)/d+1), so incremental 1-flip SA is cheap."
   status: supported. Verified E(quad)==E(verifier) on test sequences; enables ~70M flips/s in C.
2. "Small-d subsequences dominate, so the optimum must have near-bounded AP discrepancy (max |S| small)."
   status: supported. Best solutions have max |S|=5, RMS ~1; E=9555 for the best generic local search.
3. "A completely multiplicative +-1 sequence (T_d(m)=x_d*T_1(m)) collapses E to sum_m floor(650/m) T(m)^2; this beats generic search."
   status: supported, load-bearing. Gave E=5655 (buggy eval) then 4079 correctly; score 245158 vs 91215 for generic SA.
   Killed the sub-belief that "generic bit-flip SA is the right search space".
4. "Exact alternation of T (the theoretical ideal, E=sum_{odd m} floor(650/m)=2383) is reachable inside the multiplicative family."
   status: killed. Requires f(2k)=-f(2k-1) for all k; k=5 forces f(3)^2=-1. So a gap above 2383 is unavoidable.
5. "Relaxing prime powers (general multiplicative functions, 140 vars) gives a big gain over completely multiplicative."
   status: killed. 1-opt descent in that space gives only 4079->4071.
6. "Solutions found by 1-flip search are 2-flip optimal."
   status: killed. A full pair-flip descent immediately took 4047 -> 3831, and ILS with pair descent reached 3723.
7. "3-flip (and larger kick) neighbourhoods still contain improving moves from 3723."
   status: killed. Full 3-opt scan finds no improving triple; kick<=60 + 1/2-opt ILS found nothing in ~30s.
