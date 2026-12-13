# Ledger — snake (longest induced path, 7x8x9 torus)

B1: Degree-count bound |S| <= 302 (4|S|+2 <= 6(504-|S|)). status: supported (identity
    10|S| = 3022 - 2|E(T)|, so 302 needs T independent). Not reached by search.
B2: Randomized greedy + ILS (truncate prefix, regrow) is strong. status: KILLED —
    greedy 155, greedy+insertion+ILS only 192; prefix-restart ILS on best never beat 217.
B3: Warnsdorff / min-freedom lookahead helps. status: KILLED — 183 vs 188 (worse).
B4: Deep DFS with backtracking finds long snakes. status: KILLED — 178 max, and larger
    node budgets were *worse* (172) because subtrees are exhausted exhaustively.
B5: Beam search scored by "free vertices" (cnt[v]==0) is the right engine. status:
    supported — 216-218 consistently, far above all other methods.
B6: A maximal snake is an induced 2-factor (every s has exactly 2 S-neighbours), so SA on
    that formulation should reach ~0.6n. status: KILLED (for my implementation) —
    LAHC got largest component 162 (3D) and 101 (2D 20x20 vs 244 by beam); penalty
    balance/tuning never worked in the available budget.
B7: Beam quality check on 2D tori: beam reaches 0.61n vs the 2n/3 bound (92%), while 3D
    reaches 0.43n vs 3n/5 (72%). status: open — suggests room remains in 3D, but no
    better method was found in budget.
