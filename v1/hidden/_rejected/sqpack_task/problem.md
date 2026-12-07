# sqpack — packing squares of distinct sizes into a 45 x 45 board

## Task
The board is the square [0, 45] x [0, 45]. Place axis-parallel squares on it such that

- every square has an integer side length s with 1 <= s <= 22,
- **no two squares have the same side length** (so at most 22 squares are used; you choose
  which side lengths to use),
- every square has its lower-left corner at an integer point (x, y) and lies completely
  inside the board: 0 <= x, 0 <= y, x + s <= 45, y + s <= 45,
- the interiors of the squares are pairwise disjoint (squares may touch along edges or at
  corners).

**Score = total area of the placed squares** (the sum of s^2; higher is better).

## Solution file format
Plain ASCII text, one square per non-empty line, three integers separated by spaces:

    x y s

(lower-left corner (x, y), side s), written with digits only (no sign, no decimal point).
At least one square is required. File size at most 200000 bytes.

## Scoring
`python3 verify.py solution.txt` prints `SCORE <total area>` or `INVALID <reason>`.
All checks are done in exact integer arithmetic.
