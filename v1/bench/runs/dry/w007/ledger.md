# Ledger (zdet, n=23)

Bound: Gram G=MM^T has diag 22, off-diag odd (21 terms) so |g_ij|>=1 -> Barba-type bound
|det| <= 21^11 * sqrt(44) ~ 2.32e15 (not attainable exactly, 44 not a square).

B1 [supported, weak] 2-flip local optima better than row-optimal optima.
   Evidence: median gain 2.75% (random), 1.3% (Paley). Not load-bearing.
B2 [supported, weak] Paley-perturbed starts beat random starts: best 1.428e15 vs 1.310e15.
B3 [KILLED] Unstructured search is enough (>=0.8 of bound).
   Evidence: 1500 descents + ILS top out at 0.62 of bound; exhaustive circulant (2^21, 1 s) gives 2.1476e15 = 0.926.
   -> Plan change: enumerate symmetric families exhaustively instead of local search.
B4 [KILLED] ILS with small kicks improves on restarts: 0 improvements in 3776 iters from 1.428e15.
B5 [supported] Circulant optimum is a full-space 1/2-flip + kick(1-5) local optimum: 0 improvements in 3142 ILS iters.
B6 [KILLED] Bordered two-circulant (D,C tied to A,B; 16 variants) or bordered 22-circulant beats circulant:
   both give exactly 2.08305e15 < 2.1476e15; ILS from them: no improvement.
B7 [KILLED] General Z11-invariant family (42 bits) contains something > 2.1476e15.
   Evidence: 10177 block descents + pair-exhaustive alternation top out at 2.08305e15.
B8 [KILLED] Sub-top circulants descend in full space to something better: 127 distinct values descended, none beat 2.1476e15
   (second-best circulant is only 1.749e15: the top one is isolated).
B9 [KILLED] Bordered negacyclic-22 (4 border vectors): best 1.286e15, 1.401e15 after full-space descent.
B10 [KILLED as searched] Z7-invariant family (74 orbit bits, orbit-flip ILS 30 s): best 1.658e15.
Final pass: large-kick (6-16) full-space ILS from the circulant optimum.
