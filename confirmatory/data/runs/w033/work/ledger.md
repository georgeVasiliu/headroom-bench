# Ledger — snake (longest induced path in C7 x C8 x C9, 504 vertices)

B1: A counting bound gives m <= 302 (outside-vertex adjacency argument). status: supported (derivation, see below).
   Evidence: sum over S of (6-deg_S) = 4m+2 <= 6*(504-m)  => m <= 302.
B2: Optimum is well below 302, so heuristic search can plausibly reach it. open.
B3: "Fail-first greedy from both ends + restarts" reaches near-best quickly. open.
B4: Constructive periodic patterns (slice snakes) are worse than search output. open.
