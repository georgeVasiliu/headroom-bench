# Ledger

- B1: Good sequences for N=178 can be found by single-bit tabu/annealing search with incremental autocorrelation updates. Status: open.
- B2: Simple steepest descent from random starts gets stuck near F~5-6; tabu or iterated local search is needed for F>=7. Status: open.
- B3: A structured construction (Legendre/rotated) can beat generic local search at N=178. Status: open.
- B4: Full-neighborhood O(N^2) evaluation per step is affordable enough in C within 240 CPU s. Status: open.
- B5: Best known merit factor around N=178 is roughly 8-9, so E around 1800-2000 is a realistic target. Status: open.
