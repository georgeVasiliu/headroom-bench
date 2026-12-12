# Ledger — snake 7x8x9 torus

Beliefs (falsifiable):
1. [open] Every plaquette (4-cycle) contains at most 3 vertices of an induced path S, giving |S| <= 378. (counting bound)
2. [open] Randomized greedy extension from random starts reaches only ~50% of N=504 (~250), so a smarter local search is needed for >300.
3. [open] Keeping a prefix/suffix of a good path and re-growing (ruin&recreate) beats pure restart greedy.
4. [open] 2D-torus induced-path patterns (staircase) can be lifted layer-by-layer to 3D with an offset to avoid inter-layer chords.
