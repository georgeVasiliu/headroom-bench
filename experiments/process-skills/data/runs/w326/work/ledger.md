# Ledger — apdisc

B1 (load-bearing, open): E is dominated by small d (d=1..8); getting the d=1,2,4 conflict right is most of the score.
    Test: local search vs. alternating baseline (E=13.9M). Kill if small-d terms are NOT dominant after optimisation.
B2 (open): the objective is a quadratic form, so single-flip steepest descent + ILS finds near-optimal solutions.
    Test: compare steepest descent from many starts; kill if results vary wildly across restarts (=> landscape rugged, need annealing).
B3 (open): a closed-form structured sequence (Thue-Morse / Sturmian / multiplicative) beats local search.
    Test: evaluate a few candidates directly.
B4 (open): independent-per-d lower bound sum_d ceil(L_d/2) ~ 2160 is far below reachable E (constraints conflict).
    Test: estimate by looking at per-d contributions at the local optimum.
