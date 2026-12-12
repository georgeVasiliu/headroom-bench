# Ledger — polypack 47x47 heptomino packing

B1: An ILP (set packing, scipy/HiGHS) over all ~16k placements finds >=310 copies fast.
    status: open
B2: The LP/coloring bounds allow 315 (i.e. no parity obstruction kills 315). open
B3: A periodic tiling of the plane by this heptomino exists, so a 42x42 or similar
    subrectangle can be tiled perfectly and borders patched. open
B4: Local search (ruin & recreate / annealing) beats plain ILP given 1 core, 240s. open
