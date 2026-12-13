# Ledger — acorr (LABS, n=178)

Score = 15842000000 // E. Baseline (all +): E=1864105, score 8498.

Beliefs:
1. (open) A good stochastic search (SA / ILS / random-walk descent) in ~150 CPU-s of C code
   reaches E ~ 2000-2400 (merit factor ~7-8), i.e. score ~6.6-7.9e6. Kill if best E after 30s
   of a tuned method is still > 4000.
2. (open) Incremental O(n) flip-delta (maintaining the C vector) is fast enough that plain
   single-flip neighbourhoods beat anything cleverer (bit-parallel/FFT). Kill if <1e6 flips/s.
3. (open) E is always odd (C_k = n-k mod 2, so E = sum (n-k) mod 2 = 15753 mod 2 = 1).
   Supported by parity argument; predicts no even E can be found.
4. (open) Plateau moves (accepting dE = 0 flips) help escape local optima; kill if pure
   strict descent + kicks dominates.
5. (open) ILS (random-descent + multi-bit kicks, accept non-worsening) beats plain SA for
   this n. Kill if SA wins on best-E-in-10s.
