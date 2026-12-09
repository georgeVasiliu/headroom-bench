# polypack — packing copies of one heptomino into a 47 x 47 board

## Definitions
The board consists of the 47 x 47 = 2209 unit cells (x, y) with 0 <= x <= 46 and
0 <= y <= 46 (x, y integers).

The **piece** P is the following set of 7 cells (a heptomino):

    P = { (0,0), (0,1), (0,2), (0,3), (1,1), (2,0), (2,1) }

Picture (x grows to the right, y grows downwards, `X` = cell of the piece):

    X.X      y = 0
    XXX      y = 1
    X..      y = 2
    X..      y = 3

A **copy** of the piece is any set of 7 board cells obtained from P by a rotation by a
multiple of 90 degrees, optionally a reflection (mirror image), and a translation by an
integer vector. (So 8 orientations are allowed.)

## Task
Place as many copies of the piece on the board as possible such that all copies lie
completely inside the board and no two copies share a cell.
**Score = number of copies placed** (higher is better).

## Solution file format
Plain ASCII text, one copy per non-empty line. Each line lists the 7 cells of the copy as
14 integers separated by spaces:

    x1 y1 x2 y2 x3 y3 x4 y4 x5 y5 x6 y6 x7 y7

written with digits only (no sign). The 7 cells may be listed in any order. At least one
copy is required. File size at most 200000 bytes.

## Scoring
`python3 verify.py solution.txt` prints `SCORE <number of copies>` or `INVALID <reason>`.
A line whose cells are not a copy of the piece, a cell outside the board, or a cell covered
twice makes the file invalid. All checks are done in exact integer arithmetic.
