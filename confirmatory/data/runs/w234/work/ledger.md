# Ledger — snake on Z7 x Z8 x Z9 torus (504 vertices, 6-regular; = Cayley C_504(±1,±9,±72))

Beliefs:
- B1: degree counting gives m <= 302; refined with e_min(u) (min edges in u-subset, heuristic
  SA): bound stays ~270-300. status: supported — global edge bounds are NOT binding, so the
  optimum could be far above what we found.
- B2: 2D-layer "boustrophedon"/staircase constructions fail (wrap chords); staircases
  self-intersect within ~20-55 steps. status: supported.
- B3: Pósa-style rotations do NOT preserve inducedness (removed edge v_{i-1}v_i becomes a
  chord). status: killed — abandoned rotation move.
- B4: iterated greedy (truncate random suffix + greedy regrow) is weak (182); DFS-ILS with
  Warnsdorff-ordered backtracking is much better (204 in 20 s). status: supported.
- B5: middle-hole LNS (cut a path segment, DFS must re-close to the far piece) from scratch
  is weaker than end-truncation (196 vs 204) but is the only move that improved 204 -> 206.
  status: supported.
- B6: 204 is a strong local optimum of the end-truncation move set (3 configs, 45 s, no gain).
  status: supported.
