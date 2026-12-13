# Ledger

Beliefs:
1. B1: A C implementation of iterated local search (steepest descent + perturbation) on n=178 can reach E ~< 2500 within ~200s. open
2. B2: Full O(n^2) neighbourhood scan (~140k ops) is fast enough (>1M flips/s is not needed; >100k/s suffices). open
3. B3: Random restarts alone (many independent local optima) suffice; no need for tabu/SA. open
4. B4: Fixing a_1=+1 and/or skew-symmetry does not lose optimum quality. open
5. B5: Baseline all-ones E=1867155 (score 8498). supported (verified).
