# Ledger

B1. Upper bound: m <= 302 for an induced path in C7 x C8 x C9.
    Derivation: for each coordinate direction d, count components c_d over the
    72/63/56 circular lines. In a line C_n with k in-S vertices in c components,
    k <= n - c.  Summing: 2*sum_d c_d = sum_{v in S} (6 - (dx+dy+dz)) = 6m - 2(m-1) = 4m+2
    and 2*sum_d c_d <= 2*3*(504-m).  => 4m+2 <= 3024-6m => m <= 302.
    Status: open (verify numerically on small tori where optimum is known/brute-forced).

B2. Randomized Warnsdorff greedy (min onward-options, both ends) gives >= ~0.75*504.
    Status: open

B3. ILS with tail-cut perturbation beats plain random restarts.
    Status: open

B4. Optimum is in [270,302] (bound nearly tight achievable).
    Status: open
