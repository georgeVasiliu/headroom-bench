# Ledger (trisect: no Q, Q+d, Q+3d in S, d != 0)

- B1 [killed] Product A x B of optimal 1D sets (10x10=100) is within 5% of LS. Evidence: LS from empty hit 116 in 2s. -> dropped product seeds.
- B2 [supported] Plateau LS from empty reaches at least product size (116 vs 100).
- B3 [killed] Product seed beats empty start (115 vs 116). -> start from empty.
- B4 [killed] LS still improving late: last gain at 1.8s of 20s. -> long single runs are useless; change the search space instead.
- B5 [supported] Stall is LS weakness: adding c==2 perturbation moves gave 119.
- B6 [supported] Best solutions are symmetric (LS output was D2-symmetric): orbit-space LS gives 121 under d2, d4, dd, c4 within ~1s (vs 112-119 unsymmetric).
- B7 [supported] The 121 solutions are period-7 tilings (13-point tile in Z7^2: 2x2 block + 8-ring + centre) with boundary fill. Pure periodic sweep (A,B in 5..12): p7_7 = 117 is best, p8_8 = 108, all others <= 90.
- B8 [killed] A cyclic lattice tiling (index 43,47,49,53, all skews) beats 117 pure-periodic. Evidence: best 81. -> lattice family dropped.
- B9 [killed] Full-space or symmetric LS, seeded or not, gets past 121. Evidence: 13 further runs (d2, dd, c4, mx, c2, unsymmetric seeded from three different seeds, up to 60s) all <= 121. -> stop.
- Note: within the mod-7 tile family the count is 9 per interior class + at most 10 per class on residues {0,1}^2 (4x4 copies, 6 forced drops), so a 13-tile caps at 9*9 + 4*10 = 121; beating it needs a 14-point tile or a different family, neither found.
