# acorr — builder notes (do not show to solvers)
Instance: binary sequence, length 178, minimise E = sum_k C_k^2; score = floor(1e6 * 178^2 / (2E)) = 1e6 * merit factor.

(a) Greedy: steepest 1-flip descent from random (5 starts): E = 4113..4345 -> score ~3.65M-3.85M.
(b) Tabu search, full-neighbourhood numpy evaluation, 240 s (1.34M steps), random start: E=2985, **score 5307202**.
    Single-flip SA 40 s (8.8M moves): E=3057.
(c) Cleverer: exhaustive scan of the Legendre family (all primes 120..240, all rotations, periodic extension or
    truncation to length 178): best is p=163, rotation 33, periodically extended by 15: **E=2513, score 6304019**
    (family.py / polish.py; instant). Other members: p=167 -> 2601, p=179 truncated -> 2657, p=181 -> 3025.
    Tabu / SA / descent from the 2513 sequence: no improvement at all (it is a robust local optimum).
(d) Upper bound: nothing useful (E >= 89 from parity). Literature best merit factors near this length are ~8.5-9
    (found with far more compute than 240 s of Python), i.e. score ~8.5M-9M would be state of the art.
(e) Judgment: clear tiers (5.3M generic search / 5.9M-6.3M Legendre variants). RISK: this is a semi-textbook
    construction; every solver that scans primes and rotations with periodic extension lands on exactly 6304019 and
    cannot polish it. Solvers using only truncation of p=179/181 get 5.96M/5.2M, so there is some spread inside the
    family. I did not find anything above 6304019 with modest effort.
(f) Tabulation: this is the LABS / merit factor problem. Optimal values are known only for N <= 66; best-known tables
    (Boskovic et al.) cover skew-symmetric odd lengths up to 449. Even length 178 is not in those tables as far as I
    could see, and sequences cannot be recalled anyway. The problem family itself is famous.
