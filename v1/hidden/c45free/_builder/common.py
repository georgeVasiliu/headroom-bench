N = 77
def can_add(u, v, adj):
    """adj: list of int bitmasks. True if adding uv creates no C4/C5
    (no simple u-v path of length 3 or 4)."""
    if adj[u] >> v & 1: return False
    bu = 1 << u; bv = 1 << v
    nu = adj[u] & ~bv; nv = adj[v] & ~bu
    excl = ~(bu | bv)
    # length 3: u-a-b-v, a in nu, b in nv, a!=b, a~b
    a_list = []
    m = nu
    while m:
        low = m & -m; a = low.bit_length() - 1; m ^= low
        if adj[a] & nv & ~low: return False
        a_list.append(a)
    # length 4: u-a-c-b-v, a!=b, c not in {u,v}
    m = nv; b_list = []
    while m:
        low = m & -m; b_list.append(low.bit_length() - 1); m ^= low
    for a in a_list:
        aa = adj[a] & excl
        for b in b_list:
            if a != b and aa & adj[b]: return False
    return True
def edges_of(adj):
    return [(u, v) for u in range(N) for v in range(u + 1, N) if adj[u] >> v & 1]
def write(adj, path):
    with open(path, 'w') as f:
        for u, v in edges_of(adj): f.write("%d %d\n" % (u, v))
