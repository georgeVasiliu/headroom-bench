# Ledger (final)
B1: 315 (=floor(2209/7)) achievable. status: KILLED (as far as search shows).
  Evidence: exact branch&bound gives far less than area bound on small boards:
  7x7->5/7, 8x8->8/9, 9x9->10/11, 10x10->12/14, 11x11->15/17 (i.e. ~87% of area bound).
B2: LP/periodic-weighting bound (period up to 14x14) beats the area bound. status: KILLED.
  Evidence: scipy linprog dual gives 315.571 for every period tried => no linear obstruction.
B3: The piece tiles a rectangle / the plane periodically (small period). status: KILLED.
  Evidence: torus exact cover finds NO perfect tiling for periods 7x2..9x7, 14x2..14x4, 8x14.
B4: First-empty-cell DFS alone (with <=4 holes) can solve 47x47. status: KILLED.
  Evidence: 100M nodes, no completion even on 21x21; deep thrashing.
B5: Region-LNS (remove pieces touching a window, re-pack region exactly/partially) is the
  effective method. status: supported. Greedy init 270 -> LNS 276 (87.6% of 315).
B6: 276 is at/near the structural optimum (~87.5% density like small exact boards).
  status: supported (but not proven): 3 further LNS runs (randomized DFS, multi-greedy
  repack, larger windows/60k nodes) all failed to exceed 276.
