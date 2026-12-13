# Ledger (final)

- B1: 315 achievable (area bound). **KILLED** — exhaustive DLX with <=4 holes proved no packing of 315 exists (36k nodes, 0.17s), cross-validated on 10x10 against an independent Python brute force.
- B2: DLX with small hole budgets is fast. **SUPPORTED** — 5 holes exhausted in 3.3s: 314 also impossible.
- B3: piece tiles a small rectangle. **KILLED** — no 7x4/4x7/7x7/7x8/7x9/7x11 rectangle tiles (also 7x14, 7x28 etc.).
- B4: piece tiles the plane periodically. **SUPPORTED** — 7x14 torus tiling exists (14 pieces) => 100% density periodic tiling. This was the key lever.
- B5: plain MRV greedy is near-optimal. **KILLED** — greedy plateaued at 273 (86.7%) even after 28k LNS window refills; periodic-tiling phase + fill gave 283 instantly, LNS -> 290.

Final: 290 copies (solution.txt, verified).
