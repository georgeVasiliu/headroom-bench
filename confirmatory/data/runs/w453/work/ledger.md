# Ledger (final)

B1. O(N)-per-flip stochastic search (SA/TS/EO) in the full 178-bit space reaches F=N^2/(2E) ~ 5.5 (E~2850) and plateaus. (supported: all three methods, many seeds/params, 5-35 s each, 2841-3400)
B2. Legendre/m-sequence starting point beats random starts. (supported: best Legendre rotation/truncation of p=179 gives E=2657 vs ~2850 from random; but it is a deep 1-flip AND 2-flip local optimum — 15 s TS, 10 s pair-flip descent, 8 s EO all failed to improve it)
B3. Tabu search with full O(N^2) delta recomputation beats partial-neighbourhood variants at N=178. (supported: m=178 > m=40 > m=16)
B4. Pair moves (2-flip) do not escape the plateau. (supported: 0 improving pairs in 10 s from E=2657)
B5. Searching the 90-dimensional skew-symmetric subspace (a_{179-i}=(-1)^{i+1}a_i for i<=89, plus free tail bit a_178) is the best approach. (supported: 35 s run reached E=2489, score 6,364,805, vs 2657 best in full space)
B6. Exact identity E(177 skew) = 4*E(89-half) does NOT hold (only statistical); good halves do not map to good skew sequences. (killed)

Final: E=2489, score 6364805.
