# Ledger

B1: Random x gives E ~ 347k (score ~2880); structured/local-search solutions can reach far below that. open
B2: The objective is dominated by small d (d=1 alone is ~61% of random E), so optimization should focus there but must not destroy even-d terms. open
B3: E = const + 2*sum_{i<j} C_ij x_i x_j with C_ij = sum_{d|gcd(i,j)} (floor(n/d)+1-max(i,j)/d) > 0, so plain local search on flips converges to a frustrated spin-glass minimum; basin hopping needed. open
B4: A simple periodic pattern (period <= 16) beats random. open
B5: Local search from random starts reliably gets within a few % of the best known. open
