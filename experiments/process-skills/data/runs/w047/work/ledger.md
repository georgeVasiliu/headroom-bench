# Ledger — acorr (n=178, minimise E = sum C_k^2)  [FINAL]

Baseline: all-plus E = 1864105 (score 8498). Final: E = 2697, score 5,873,934.

Beliefs:
1. [supported] Tabu search over single-bit flips with a FULL neighbourhood and SHORT tenure
   (4-16, randomised per restart) plus long runs (~250k-350k iters before restart) reaches
   E ~ 2700 for n=178 in ~70 CPU-s. Evidence: tenure 20-60 -> 3049; tenure 5-15 -> 2705/2697.
2. [killed] Skew-symmetric restriction (89 free bits) helps for n=178. It does not: best skew
   runs (E=3593/3601/3809) were clearly worse than unrestricted (2697) at equal time. Also
   numerically, for small n the skew class only forces C_k = 0 for even k >= n/2, not all even k.
3. [killed] A restricted candidate list (40 of 178 moves/iter) buys speed without quality loss.
   It loses: 3225 vs 3033 at 8 s. The full neighbourhood is worth its cost.
4. [supported] Random restarts with short stagnation limits are bad (>=20000 iters/restart gives
   ~3030 vs 2705 for one long walk); extreme-value statistics favour long walks.
5. [supported] The best tabu solutions are already 1-flip AND 2-flip locally optimal (polish.c
   improved nothing), so cheap post-polishing is worthless here.
6. [open] 3-flip / memetic moves could still improve E below 2697 (untested, budget exhausted).
7. [open] Best-known E for n=178 is probably ~1900 (merit factor ~8.3); 2697 (MF 5.9) leaves room
   that would need orders of magnitude more CPU than the 240 s allowed.
