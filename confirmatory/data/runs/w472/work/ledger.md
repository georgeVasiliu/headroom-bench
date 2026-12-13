# Ledger

B1 (open): The piece tiles some rectangle (so a periodic pattern can be clipped to the board).
B2 (open): Max possible is 315 (4 holes) and reachable by local search from random greedy.
B3 (open): Random greedy + "kick" local search (add piece by evicting <=1 piece) reaches >=310.
B4 (open): A colouring invariant gives an upper bound < 315.
B5 (open): Window DFS repacking beats pure kick search.

Evidence:
- Rect tests 1..14 x 1..14 (area%7==0): all NOT tileable -> B1 badly supported (killed for small rects).
