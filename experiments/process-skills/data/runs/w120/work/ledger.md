# Ledger — snake (longest induced path in 7x8x9 torus, 504 vertices)

B1: Randomized Warnsdorff greedy (both-ended) + restarts reaches >= 200.   KILLED-as-stated
    -> reaches ~185-200 in seconds; plateau ~200-205 even with 30s of ILS.
B2: ILS (truncate/regrow) beats plain restarts.   SUPPORTED (small)
    -> plain restarts ~190-196; ILS on top of best gives 200-203.
B3: Counting bound m <= 302 is loose; realistic optimum ~230-270.   OPEN
    -> structured "column-run" constructions suggest ~224-250 is attainable;
       heuristics stayed at 203.
B4: Both-end growth beats one-end.   SUPPORTED (one-end code crashed/was worse).
B5: Warnsdorff ("fewest onward options first") beats uniform choice.   SUPPORTED
    -> randpct 0-40 all fine, 60 slightly better; tie-breaking matters little.
B6: "Reroute" move (delete middle segment, reconnect the two ends by an induced
    path longer than the deleted segment) improves the path.   KILLED
    -> needs a path to a *specific* vertex b longer than the removed piece; blind
       DFS (and distance-guided search, which yields only *short* connections)
       almost never succeeds. 0 successes in ~1e6 attempts.
