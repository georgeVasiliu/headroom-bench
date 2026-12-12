# Ledger

B1. Counting bound m <= 302 (boundary edges 4m+2 <= 6(504-m)). Status: supported (math).
B2. Randomized greedy alone plateaus ~168; needs backtracking/beam. Status: killed (1.2M restarts -> 168).
B3. DFS with Warnsdorff backtracking beats greedy: 202. Status: supported.
B4. Beam search (score=freeCount-2*nc) beats DFS: 216. Status: supported.
B5. LNS seeding (prefix of best + beam) helps. Status: open, test next.
B6. Rollout evaluation in beam scoring gives more. Status: open.
