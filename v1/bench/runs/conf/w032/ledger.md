# Ledger (acorr N=178, LABS)

- B1 [open] A C tabu search can be compiled and run from a runner script (gcc present). Kill: gcc missing -> fall back to numpy.
- B2 [open] Rotated/truncated Legendre starts (p=179,181,173) give better tabu results than random starts at equal time. Kill: random-start best E <= Legendre-start best E in equal-time test.
- B3 [open] Iterated perturbation from the best-so-far (ILS) beats independent restarts. Kill: equal-time ILS run fails to improve over restart result.
- B4 [open] Walk length ~ a few N per restart is better than very long walks (20N+). Kill: long walks reach lower E at equal time.
- B5 [open] Single-flip tabu reaches F > 7 (E < 2263) within budget. Kill: best stays above after ~100 s.

## Round 1 (16 s): B1 supported (gcc ok, 170k tabu iters/s). B2 supported: Legendre starts E=2513 vs random 2777.
## Round 2 (24 s): B3 KILLED: ILS from best (pert 8/L500, pert 20/L3000) never beat 2513 -> drop ILS, keep independent structured starts.
   B4 supported: L=5000 walks gave 2657 vs 2513 for L=500 (more starts matter more than depth).
- B6 [open] Appended rotated Legendre (p=167 or 163, periodic extension to 178; JKS ratio ~1.06) starts beat truncated p=179/181 starts. Kill: p=167/163 best E >= best of p=179/181/173 at equal time.
- B7 [open] Small random perturbation of Legendre starts (pert 4-12) adds useful diversity. Kill: no gain over pert 0 cycles.

## Round 3 (24 s): p=167/163 alone -> 2513; p=173..181 pert 6 -> 2513; all, L=200 -> 2513. Two DIFFERENT sequences with E=2513; ILS never improved.
   B6 killed (no gain from appended primes; equal). B7 killed (pert 6 no gain).
   Surprise -> new belief:
- B8 [open] The tabu walk actually improves on the raw Legendre start energy (best final E clearly below best start E). Kill: best start E == best final E (search is adding nothing; 2513 is just the construction). If killed: stop spending on tabu depth, widen the structured family and/or change neighbourhood.

## Round 4 (6 s): B8 KILLED: best start E = 2513 = best final; 2513 is the raw construction, tabu adds nothing and ILS cannot leave it downward.
   B5 killed in its current form (full-space single-flip tabu from random = F 5.7, from Legendre = construction value).
   Plan rewrite: abandon Legendre+tabu. Restrict search to a denser subspace instead:
- B9 [open] Skew-symmetric tabu at odd length 179/177 (90 free bits, odd shifts vanish, 4x cheaper moves) reaches F>=7 (E<=2288 at 179) within ~10 s, so that deleting/adding one element leaves E178 < 2513. Kill: derived best E178 >= 2513 after 10 s at both walk lengths tried.
- B10 [open] Full-space tabu polish of a derived 178 sequence lowers E further by >2%. Kill: no gain.

## Round 5 (12 s): B9 supported in part: skew 179 reaches F=6.81 in 6 s (L=1000 >> L=20000), derived 178 = 2553.
## Round 6 (18 s): B10 KILLED: derived sequences are already 1-flip local minima; tabu polish gains 0 -> no polish stage.
   B9 supported: derived 2473 (179, L=300) and 2457 (177, L=1000) < 2513. Surprise: derive penalty varies +32..+200, and the best derived did not come from the best skew.
- B11 [open] Deriving from every new walk-best within 8% of the best skew energy (not only walk ends within 4%) yields lower E178 at equal time. Kill: 55 s run no better than 2457.

## Round 7 (55 s): B11 supported: sk177 L=1000 with dense deriving -> skew F=7.25, derived E178=2265 (F=6.994). Exploit: spend the rest on the same configuration, new seed.
