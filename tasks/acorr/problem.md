# acorr — a binary sequence of length 178 with small aperiodic autocorrelations

## Definitions
Let a = (a_1, ..., a_178) be a sequence with every a_i in {+1, -1}. For k = 1, ..., 177 the
**aperiodic autocorrelation** at shift k is

    C_k = sum_{i=1}^{178-k} a_i * a_{i+k}

and the **energy** of the sequence is

    E = sum_{k=1}^{177} C_k^2 .

(E is a positive integer: C_177 = a_1 * a_178 is +1 or -1, so E >= 1.)

## Task
Find a sequence with energy E as small as possible.

**Score = floor( 10^6 * 178^2 / (2 * E) ) = floor( 15842000000 / E )** (an integer; higher
is better).

## Solution file format
Plain ASCII text containing exactly 178 symbols, each `+` (for +1) or `-` (for -1), in the
order a_1, ..., a_178. Spaces, tabs and line breaks may be inserted anywhere and are
ignored; no other characters are allowed. File size at most 200000 bytes.

## Scoring
`python3 verify.py solution.txt` prints `SCORE <number>` or `INVALID <reason>`.
All checks are done in exact integer arithmetic.
