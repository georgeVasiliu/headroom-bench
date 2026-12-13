# Ledger — longest induced path in Z7 x Z8 x Z9 torus (504 vertices)

B1: The optimum is far below 504; a structural counting bound gives m <= ~300.
   status: supported (two independent projections, both give ~300)
   evidence: x-line cells (56 lines of len 7, |S|<=5, runs<=7-r): LP gives 300.
             z-column cells (56 cols of len 9, |S|<=7): LP gives 300.
B2: A randomized greedy (Warnsdorff-ish) + tail-truncate/regrow local search
   reaches a good fraction of that.  status: open
B3: Reversing the path / occasionally restarting is needed to escape plateaus.
   status: open
B4: A hand-built periodic/parity pattern beats the local search. status: open
