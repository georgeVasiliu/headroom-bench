# Notes (reformulate-first)

G = C7 [] C8 [] C9, 504 vertices, 6-regular.

Reps:
1. Vertex sequence (path order), grow one vertex at a time; chord check is O(36). Space huge.
2. Vertex subset S with G[S] a path (induced). Equivalent; local moves on S.
3. Rule/pattern-based (periodic coil). Small space, good if optimum is periodic.

Density bound (rep 2): |S|=c, e(S,Sbar)=6c-2(c-1)=4c+2 <= 6(504-c) => c <= 302.2 => c<=302.
(For c=302: complement has 202 verts, exactly 1 internal edge, every complement vertex has all 6 nbrs in S.)

Chosen: rep 1/2 hybrid = randomized greedy growth + LNS ("ruin & recreate": truncate a
prefix at a random point, regrow with randomized Warnsdorff). Keeps valid path at all times.
