# Ledger

Plan v1: segment-replacement local search on a single induced path (remove k interior vertices, DFS for a longer/equal induced reconnection; end regrow moves), random seed.

Reference: counting bound m <= 302.

- B1 [killed] Plateau-only segment search reaches >= 215 in ~20 s. Evidence: froze at 188 / 194 within 5 s. -> plan change: needed downhill moves or structure.
- B4 [killed] One long plateau run keeps improving. Evidence: flat after 5 s. -> no long runs of that variant.
- B5 [killed, by arithmetic] A line/connector structured seed is worth building (~250). Evidence: counting 2D line/connector constraints caps that family at ~197-202 for all three axes; not above what search already gets. -> dropped structure, fix the search.
- Surprise: p had zero effect (identical output for p=.25/.6) -> -1 moves impossible by local parity; downhill must be -2. Fixed ("short mode": accept first reconnection >= k-2 w.p. p).
- B2 [supported] Downhill (-2) moves beat plateau search. Evidence: same seed, 8 s: p=0.003 -> 201, 0.03 -> 205, 0.1 -> 206, 0.3 -> 206 (cur drifting 200); plateau-only 193.
- B3 [killed] Larger windows help. Evidence: K=10 -> 202, K=6 -> 205/206, K=4 -> 200. -> keep K=6.
- B6 [open] At p=0.1,K=6 the run is not converged at 8 s; a 60 s run reaches >= 215. KILL if < 210 or flat after 20 s -> then switch to restarts / cooling.
- B7 [open] Cooling (p 0.1 -> 0.03 -> 0.01) from the long-run result adds more than continuing at p=0.1.
- B6 [killed] 60 s at p=0.1 reaches >= 215. Evidence: 206 -> 209 in 55 s, hovering 204-209. -> switched to cooling.
- B7 [killed] Cooling to p=0.03 from 209 adds more. Evidence: 45 s, no gain. -> last pass tried hotter (p=0.2): drifted to 195, no gain.
Final: 209 (verified). Budget spent (234.3 / 240 s).
