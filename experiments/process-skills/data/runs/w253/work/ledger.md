# Ledger — acorr (n=178, minimise E = sum C_k^2, score = 15842000000//E)

1. Tabu search (full neighbourhood) alone finds only F~5.5-6 at n=178/100 — SUPPORTED
   (E=2873 at n=178; E=830 at n=100 where records are ~517). The plain search is the
   bottleneck, not the CPU budget.
2. Restart-from-perturbed-elite beats scratch restarts — SUPPORTED (283 runs / 1.7M iters
   kept E=2657 but never improved it; short-run variety matters).
3. Constructions (rotated Legendre p=179 truncated, m-sequences) give only F~6 — KILLED the
   hope of a free structural win (best E=2657).
4. Skew-symmetric reduction (search 177 with 89 free bits, C_odd=0, then append/prepend one
   element: E178 = E177 + 177 + 2*sum_k C_k a_{178-k}) is the best space found: same CPU
   gives E178=2489 vs 2657 from constructions and 2873 from scratch. SUPPORTED.
5. Pair-flip delta must correct the double-counted a_i*a_{178-i} term at shift 178-2i — a real
   bug that a self-test (recompute E from scratch) catches; keep that test.
Result: E=2585 (score 6128433); best seen during runs was E=2489 (score 6364805), lost because
/tmp is not persistent between bash calls — always write candidates under /work.
