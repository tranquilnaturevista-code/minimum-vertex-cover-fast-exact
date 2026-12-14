"""Exact minimum vertex cover sizes for a batch of undirected graphs.

Reads the single batch file in /input (<id>.in) and writes one integer
per graph to /output/<id>.out.  Input: T, then per graph "N M" and M
edge lines "u v" (edges may repeat, in either order).

Method (per graph): a minimum vertex cover is the complement of a
maximum independent set, so the solver computes alpha(G) and answers
N - alpha(G).

  * Kernel: isolated and leaf vertices are taken into the independent
    set (a leaf is in some maximum independent set), removing the leaf
    and its neighbour, until the minimum degree is at least 2.  This
    dissolves trees and forests completely.
  * The remaining graph is split into connected components (bitset
    frontier expansion), which are solved independently; a component
    that is a simple cycle contributes floor(k/2).
  * Bipartite components (detected during the same frontier expansion)
    are solved exactly by Koenig's theorem: cover = maximum matching
    (greedy matching plus Kuhn augmenting paths).
  * Other components use a Tomita-style branch and bound for a maximum
    clique in the complement graph (equivalently a maximum independent
    set in G), with greedy colouring of the complement as the upper
    bound, a greedy independent set as the initial lower bound, and
    vertices renumbered by ascending degree when the component is
    sparse enough for the ordering to pay for the remapping.

All adjacency is kept in Python int bitmasks; standard library only.
"""

import os

BITS = [1 << i for i in range(64)]


def _alpha_clique(verts, degs, comp, adj, n, renumber):
    """Size of a maximum independent set of one connected component.

    verts/degs describe the component (degs are degrees inside it),
    comp is its vertex mask in the original labelling, adj the full
    adjacency bitmasks.
    """
    k = len(verts)
    if renumber:
        # Ascending degree in G = descending degree in the complement,
        # which makes the greedy colouring bound tighter.
        order_v = sorted(range(k), key=degs.__getitem__)
        verts = [verts[i] for i in order_v]
        pos = [0] * n
        for i, v in enumerate(verts):
            pos[v] = i
        radj = [0] * k
        for i, v in enumerate(verts):
            nb = adj[v] & comp
            r = 0
            while nb:
                b = nb & -nb
                r |= BITS[pos[b.bit_length() - 1]]
                nb ^= b
            radj[i] = r
        order = list(range(k))
    elif comp == (1 << n) - 1:
        radj = adj
        order = sorted(range(k), key=degs.__getitem__)
    else:
        pos = [0] * n
        for i, v in enumerate(verts):
            pos[v] = i
        radj = [0] * k
        for i, v in enumerate(verts):
            nb = adj[v] & comp
            r = 0
            while nb:
                b = nb & -nb
                r |= BITS[pos[b.bit_length() - 1]]
                nb ^= b
            radj[i] = r
        order = sorted(range(k), key=lambda i: radj[i].bit_count())

    full = (1 << k) - 1
    # Complement adjacency (closed: includes the vertex itself, since
    # radj has no self-loop), its negation for colouring, and the open
    # complement adjacency for branching.
    ccadj = [full & ~r for r in radj]
    cadj = [c ^ BITS[i] for i, c in enumerate(ccadj)]
    ncc = [~c for c in ccadj]

    # Greedy independent set, lowest degree first: initial lower bound.
    mm = full
    best = 0
    for v in order:
        if mm & BITS[v]:
            best += 1
            mm &= ~radj[v]

    def expand(P, cur):
        nonlocal best
        # Greedy colouring of the complement graph restricted to P.
        # Vertices are packed with their colour number (v | colour<<6)
        # in non-decreasing colour order; a colour class is a clique
        # in G, so cur + colour bounds any independent set below here.
        vs = []
        va = vs.append
        colour = 0
        unc = P
        while unc:
            colour += 64
            avail = unc
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                va(v | colour)
                unc ^= b
                avail &= ncc[v]
        for x in reversed(vs):
            if cur + (x >> 6) <= best:
                return
            v = x & 63
            new_p = P & cadj[v]
            if new_p:
                expand(new_p, cur + 1)
            elif cur + 1 > best:
                best = cur + 1
            P ^= BITS[v]

    expand(full, 0)
    return best


def _matching_size(left_mask, right_mask, adj, n):
    """Maximum bipartite matching size: greedy matching, then Kuhn
    augmenting paths for the left vertices the greedy pass left over."""
    match_r = [-1] * n
    free_r = right_mask
    unmatched = 0
    res = 0
    m = left_mask
    while m:
        b = m & -m
        u = b.bit_length() - 1
        m ^= b
        cand = adj[u] & free_r
        if cand:
            bb = cand & -cand
            match_r[bb.bit_length() - 1] = u
            free_r ^= bb
            res += 1
        else:
            unmatched |= b
    if not unmatched:
        return res

    def augment(u, seen):
        nb = adj[u]
        while nb:
            b = nb & -nb
            v = b.bit_length() - 1
            nb ^= b
            if seen >> v & 1:
                continue
            seen |= b
            if match_r[v] < 0 or augment(match_r[v], seen):
                match_r[v] = u
                return True
        return False

    m = unmatched
    while m:
        b = m & -m
        if augment(b.bit_length() - 1, 0):
            res += 1
        m ^= b
    return res


def min_vertex_cover(n, adj):
    """Exact minimum vertex cover size of the graph (n, adj bitmasks)."""
    mask = (1 << n) - 1
    add = 0  # vertices already committed to the independent set

    # Leaf/isolated kernel: some maximum independent set contains any
    # leaf (and every isolated vertex), so take it and delete it and
    # its neighbour.
    degs0 = [a.bit_count() for a in adj]
    if n > 1 and min(degs0) == n - 1:
        return n - 1  # complete graph
    shrunk = False
    if min(degs0) <= 1:
        alive = mask
        while True:
            m = alive
            leaf = -1
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                if (adj[v] & alive).bit_count() <= 1:
                    leaf = v
                    break
            if leaf < 0:
                break
            add += 1
            alive &= ~BITS[leaf]
            alive &= ~adj[leaf]
        mask = alive
        shrunk = True
    if not mask:
        return n - add

    total_alpha = add
    rest = mask
    while rest:
        # One connected component by frontier expansion, two-colouring
        # it on the way to detect bipartiteness.
        b = rest & -rest
        comp = b
        frontier = b
        col_a = b
        col_b = 0
        is_bip = True
        turn = 0
        while frontier:
            nxt = 0
            f = frontier
            while f:
                bb = f & -f
                nxt |= adj[bb.bit_length() - 1]
                f ^= bb
            if is_bip:
                if turn == 0:
                    if nxt & col_a:
                        is_bip = False
                    else:
                        col_b |= nxt & rest
                else:
                    if nxt & col_b:
                        is_bip = False
                    else:
                        col_a |= nxt & rest
                turn ^= 1
            frontier = nxt & rest & ~comp
            comp |= frontier
        rest &= ~comp

        k = comp.bit_count()
        if k == 1:
            total_alpha += 1
            continue
        if is_bip:
            # Koenig: minimum cover = maximum matching.
            if col_a.bit_count() <= col_b.bit_count():
                left, right = col_a, col_b
            else:
                left, right = col_b, col_a
            total_alpha += k - _matching_size(left, right, adj, n)
            continue

        if not shrunk and comp == mask:
            verts = list(range(n))
            degs = degs0
            degsum = sum(degs0)
            maxd = max(degs0)
        else:
            verts = []
            degs = []
            degsum = 0
            maxd = 0
            m = comp
            while m:
                bb = m & -m
                v = bb.bit_length() - 1
                m ^= bb
                d = (adj[v] & comp).bit_count()
                verts.append(v)
                degs.append(d)
                degsum += d
                if d > maxd:
                    maxd = d
        if maxd <= 2:  # a simple cycle
            total_alpha += k // 2
            continue
        renumber = degsum <= 10 * k and k >= 18
        total_alpha += _alpha_clique(verts, degs, comp, adj, n, renumber)

    return n - total_alpha


def solve_batch(data):
    """Parse the whole batch (bytes) and return the answer lines."""
    ints = list(map(int, data.split()))
    t = ints[0]
    i = 1
    out = []
    append = out.append
    bits = BITS
    for _ in range(t):
        n = ints[i]
        m = ints[i + 1]
        i += 2
        adj = [0] * n
        seg = ints[i:i + 2 * m]
        i += 2 * m
        for u, v in zip(seg[0::2], seg[1::2]):
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        append(str(min_vertex_cover(n, adj)))
    return "\n".join(out) + "\n"


def main():
    names = []
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve_batch(data)
        out_path = "/output/" + name[:-3] + ".out"
        try:
            with open(out_path, "w") as fh:
                fh.write(result)
        except OSError:
            os.makedirs("/output", exist_ok=True)
            with open(out_path, "w") as fh:
                fh.write(result)
    else:
        # No graded input present (e.g. the public sample check):
        # fall back to stdin/stdout.
        import sys

        data = sys.stdin.buffer.read()
        if data.split():
            sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()
