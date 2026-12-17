import os
import sys


def parse(data):
    toks = data.split()
    pos = 0
    T = int(toks[pos]); pos += 1
    graphs = []
    for _ in range(T):
        N = int(toks[pos]); M = int(toks[pos + 1]); pos += 2
        adj = [0] * N
        for _ in range(M):
            u = int(toks[pos]); v = int(toks[pos + 1]); pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        graphs.append((N, adj))
    return graphs


def popcount(x):
    return x.bit_count()


def kuhn_matching(adj, R, side_u, side_v):
    """Maximum matching on bipartite split of R. side_u/side_v: vertex masks."""
    u_list = []
    m = side_u
    while m:
        b = m & -m
        m ^= b
        u_list.append(b.bit_length() - 1)
    match_v = {}
    for u in u_list:
        seen = set()
        stack = [(u, iter_v_of(adj[u] & side_v))]
        # simple DFS augment (Kuhn)
        chain = []
        while stack:
            cur, it = stack[-1]
            found = None
            for v in it:
                if v not in seen:
                    seen.add(v)
                    found = v
                    break
            if found is None:
                stack.pop()
                if chain:
                    chain.pop()
                continue
            if found not in match_v:
                match_v[found] = u
                break
            stack.append((match_v[found], iter_v_of(adj[match_v[found]] & side_v)))
            chain.append(found)
        # if stack emptied without break, no augment
    return len(match_v)


def iter_v_of(mask):
    m = mask
    out = []
    while m:
        b = m & -m
        m ^= b
        out.append(b.bit_length() - 1)
    return out


def konig_size(adj, R):
    """Min vertex cover of bipartite induced subgraph = max matching (Kőnig)."""
    # 2-color via BFS
    color = {}
    edges_u = set()
    edges_v = set()
    m = R
    while m:
        b = m & -m
        m ^= b
        s = b.bit_length() - 1
        if s in color:
            continue
        color[s] = 0
        edges_u.add(s)
        stack = [s]
        while stack:
            x = stack.pop()
            nb = iter_v_of(adj[x] & R)
            for y in nb:
                if y not in color:
                    color[y] = color[x] ^ 1
                    (edges_u if color[y] == 0 else edges_v).add(y)
                    stack.append(y)
    side_v = 0
    for v in edges_v:
        side_v |= 1 << v
    # Kuhn's algorithm (recursive augment), bitmask visited
    match_v = {}
    us = sorted(edges_u, key=lambda u: -popcount(adj[u] & side_v))

    def try_aug(u, visited):
        nb = adj[u] & side_v & ~visited
        while nb:
            b = nb & -nb
            nb ^= b
            visited |= b
            v = b.bit_length() - 1
            if v not in match_v or try_aug(match_v[v], visited):
                match_v[v] = u
                return True
        return False

    for u in us:
        try_aug(u, 0)
    return len(match_v)


def greedy_matching_lower(R, adj):
    """Greedy maximal matching size — cheap lower bound."""
    count = 0
    used = 0
    m = R
    while m:
        b = m & -m
        m ^= b
        u = b.bit_length() - 1
        if (used >> u) & 1:
            continue
        nb = adj[u] & R & ~used
        if nb:
            e = nb & -nb
            v = e.bit_length() - 1
            if v != u:
                used |= b | e
                count += 1
    return count


def clique_cover_lower(R, adj, first_seed):
    """Greedy clique-cover lower bound: partition R into cliques of G;
    every clique of size k needs >= k-1 cover vertices. LB = |R| - #cliques.
    first_seed: reuse the branching vertex (max degree) as first seed."""
    n_tot = R.bit_count()
    uncovered = R
    cliques = 0
    first = True
    while uncovered:
        if first and first_seed >= 0 and (uncovered >> first_seed) & 1:
            best_v = first_seed
            first = False
        else:
            b = uncovered & -uncovered
            best_v = b.bit_length() - 1
            first = False
        clique = 1 << best_v
        cand = uncovered & adj[best_v]
        while cand:
            c = cand & -cand
            cand ^= c
            clique |= c
            cand &= adj[c.bit_length() - 1]
        uncovered &= ~clique
        cliques += 1
    return n_tot - cliques


def vc_bb(R, adj, chosen, best):
    """Branch & bound min vertex cover on induced subgraph R (bitmask adj shared,
    mutated with exact undo). Returns best (min cover size for this subtree)."""
    undo = []
    # reductions at every node: leaf/isolated removal + degree-2 folding
    while R:
        progress = False
        m = R
        while m:
            b = m & -m
            m ^= b
            v = b.bit_length() - 1
            nb = adj[v] & R
            d = nb.bit_count()
            if d == 1:
                chosen += 1
                R &= ~(b | nb)
                progress = True
                break
            if d == 0:
                R &= ~b
                progress = True
                break
            if d == 2:
                v1b = nb & -nb
                nb2 = nb ^ v1b
                v2b = nb2
                v1 = v1b.bit_length() - 1
                v2 = v2b.bit_length() - 1
                if not (adj[v1] >> v2) & 1:
                    # fold: x repurposes v's slot; cover grows by 1
                    xs = (adj[v1] | adj[v2]) & R & ~b & ~v1b & ~v2b
                    undo.append((v, adj[v]))
                    undo.append((v1, adj[v1]))
                    undo.append((v2, adj[v2]))
                    ys = xs
                    my = ys
                    while my:
                        yb = my & -my
                        my ^= yb
                        y = yb.bit_length() - 1
                        undo.append((y, adj[y]))
                        adj[y] = (adj[y] & ~v1b & ~v2b) | b
                    adj[v] = xs
                    adj[v1] = 0
                    adj[v2] = 0
                    chosen += 1
                    R &= ~(v1b | v2b)
                    progress = True
                    break
        if not progress:
            break
    if R == 0:
        result = chosen if chosen < best else best
        for i, old in reversed(undo):
            adj[i] = old
        return result
    # single pass: max-degree vertex (branching vertex + first clique seed)
    best_v = -1
    best_d = -1
    best_nb = 0
    m = R
    while m:
        b = m & -m
        m ^= b
        v = b.bit_length() - 1
        nb = adj[v] & R
        d = nb.bit_count()
        if d > best_d:
            best_d = d
            best_v = v
            best_nb = nb
    # bound: greedy clique cover seeded with the branching vertex
    lb = clique_cover_lower(R, adj, best_v)
    if chosen + lb >= best:
        result = best
        for i, old in reversed(undo):
            adj[i] = old
        return result
    bv = 1 << best_v
    # branch: v NOT in cover -> all neighbors in cover (bigger reduction first)
    r2 = vc_bb(R & ~(bv | best_nb), adj, chosen + best_d, best)
    if r2 < best:
        best = r2
    # branch: best_v in cover
    r1 = vc_bb(R & ~bv, adj, chosen + 1, best)
    if r1 < best:
        best = r1
    result = best
    for i, old in reversed(undo):
        adj[i] = old
    return result


def vc_bb_wrapper(R, adj):
    if R == 0:
        return 0
    # greedy initial upper bound: repeatedly take max-degree vertex into cover
    best = 0
    Rm = R
    while Rm:
        best_v = -1
        best_d = -1
        m = Rm
        while m:
            b = m & -m
            m ^= b
            d = (adj[b.bit_length() - 1] & Rm).bit_count()
            if d > best_d:
                best_d = d
                best_v = b.bit_length() - 1
        if best_d <= 1:
            # finish with leaf rule: take neighbor of each leaf
            m = Rm
            while m:
                b = m & -m
                m ^= b
                v = b.bit_length() - 1
                nb = adj[v] & Rm
                if nb:
                    best += 1
                    Rm &= ~(b | nb)
                else:
                    Rm &= ~b
            break
        best += 1
        Rm &= ~(1 << best_v)
    return vc_bb(R, adj, 0, best)


def mis_on_complement(R, adjC, adj, best):
    """Max independent set size on induced subgraph of complement graph.
    adjC: complement adjacency within R (bitmasks). Returns MIS size."""
    if R == 0:
        return 0
    # greedy coloring bound
    # order vertices by degree in adjC descending
    verts = []
    m = R
    while m:
        b = m & -m
        m ^= b
        verts.append((popcount(adjC[b.bit_length() - 1] & R), b.bit_length() - 1))
    verts.sort(reverse=True)
    # color classes
    classes = []  # each class is a mask of an independent set in adjC (clique in adj)
    color_of = {}
    for _, v in verts:
        placed = False
        for ci, cls in enumerate(classes):
            if not (cls & adjC[v] & R):
                classes[ci] |= 1 << v
                color_of[v] = ci
                placed = True
                break
        if not placed:
            color_of[v] = len(classes)
            classes.append(1 << v)
    lb = len(classes)  # coloring bound: clique cover of complement = MIS >= #classes? 
    # Actually greedy coloring of adjC gives upper bound on clique number of adj,
    # i.e. MIS in adjC >= ... no: coloring of adjC partitions R into independent sets
    # of adjC = cliques of adj. MIS of adjC can take at most 1 from each clique of adj.
    # So MIS(adjC) <= number of classes. That's an UPPER bound for MIS... wrong direction.
    # For MIS search we need: current IS size + colors of remaining >= best -> prune.
    # Greedy coloring of remaining subgraph gives upper bound on any clique, hence
    # lower... Standard Tomita: number of colors = upper bound on clique size.
    # We are doing MIS on adjC = max clique on adj. So Tomita on adj works.
    return None  # placeholder


def solve_component(adj, n, start):
    comp = 0
    stack = [start]
    while stack:
        x = stack.pop()
        if (comp >> x) & 1:
            continue
        comp |= 1 << x
        m = adj[x] & ~comp
        while m:
            b = m & -m
            m ^= b
            stack.append(b.bit_length() - 1)
    R = comp
    cover = 0
    # leaf/isolated reduction (safe for min vertex cover)
    changed = True
    while changed:
        changed = False
        m = R
        while m:
            b = m & -m
            m ^= b
            v = b.bit_length() - 1
            nb = adj[v] & R
            d = popcount(nb)
            if d <= 1:
                if d == 1:
                    cover += 1  # its sole neighbor joins the cover
                    R &= ~(b | nb)
                else:
                    R &= ~b
                changed = True
                break
    if R == 0:
        return cover
    # bipartite check
    is_bip = True
    color = {}
    m = R
    while m and is_bip:
        b = m & -m
        m ^= b
        s = b.bit_length() - 1
        if s not in color:
            color[s] = 0
            stack = [s]
            while stack and is_bip:
                x = stack.pop()
                nbm = adj[x] & R
                while nbm:
                    e = nbm & -nbm
                    nbm ^= e
                    y = e.bit_length() - 1
                    if y not in color:
                        color[y] = color[x] ^ 1
                        stack.append(y)
                    elif color[y] == color[x]:
                        is_bip = False
                        break
    if is_bip:
        return cover + konig_size(adj, R)
    # density decision: if induced subgraph dense, solve MIS on complement
    nv = popcount(R)
    ne = 0
    m = R
    while m:
        b = m & -m
        m ^= b
        v = b.bit_length() - 1
        ne += popcount(adj[v] & R)
    ne //= 2
    if ne * 2 > nv * (nv - 1) // 2:
        # dense: max independent set on complement
        adjC = {}
        m = R
        while m:
            b = m & -m
            m ^= b
            v = b.bit_length() - 1
            full_within = R & ~(1 << v)
            adjC[v] = full_within & ~adj[v]
        alpha = mis_coloring(R, adj, adjC)
        return cover + (nv - alpha)
    return cover + vc_bb_wrapper(R, adj)


def mis_coloring(R, adj, adjC):
    """Exact MIS on graph (R, adj) using branching on complement-neighborhoods.
    adjC must be the complement adjacency within R. Uses Tomita-style on adj:
    max clique on adj == MIS. Actually here we compute MIS directly on adj via
    complement-aware coloring bound: color the remaining vertices by greedy
    coloring of adjC-independent... Simpler correct bound: for MIS, a valid
    bound is: remaining MIS <= number of vertices; better: greedy coloring of
    adjC (independent sets of adjC are cliques of adj? no).
    We use the classic MIS bound: greedy coloring of the graph itself gives
    upper bound on clique number, not MIS. For MIS the standard bound: MIS
    remaining <= remaining count, and improved: each color class of greedy
    coloring of adj (independent in adj) contributes at most... hmm.
    Correct simple bound for MIS: partition remaining into cliques (of adj);
    MIS takes <=1 per clique. Cliques of adj = independent sets of adjC.
    So greedy-color adjC (independent sets of adjC), each class is a clique
    in adj, so MIS of adj <= number of classes. That IS a valid upper bound
    for MIS. Good: bound = greedy number of classes of adjC."""
    best = 0

    def expand(Rm, size):
        nonlocal best
        if Rm == 0:
            if size > best:
                best = size
            return
        if size + popcount(Rm) <= best:
            return
        # bound via greedy classes of adjC
        classes = []
        m = Rm
        order = []
        while m:
            b = m & -m
            m ^= b
            order.append(b.bit_length() - 1)
        # order by fewest adjC-neighbors first? just given order
        for v in order:
            placed = False
            for ci in range(len(classes)):
                if not (classes[ci] & adjC[v] & Rm):
                    classes[ci] |= 1 << v
                    placed = True
                    break
            if not placed:
                classes.append(1 << v)
        if size + len(classes) <= best:
            return
        # branch: pick vertex with max adj-degree within Rm (min adjC degree)
        best_v = -1
        best_d = -1
        m = Rm
        while m:
            b = m & -m
            m ^= b
            v = b.bit_length() - 1
            d = popcount(adj[v] & Rm)
            if d > best_d:
                best_d = d
                best_v = v
        bv = 1 << best_v
        # case: best_v in IS
        expand(Rm & ~(bv | adj[best_v]), size + 1)
        # case: best_v not in IS -> it must be covered... for MIS simply exclude
        expand(Rm & ~bv, size)
        return

    expand(R, 0)
    return best


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    files = [f for f in os.listdir(in_dir)
             if os.path.isfile(os.path.join(in_dir, f))]
    path = os.path.join(in_dir, files[0])
    with open(path, "rb") as f:
        data = f.read().decode()
    name = os.path.splitext(files[0])[0]
    graphs = parse(data)
    out_lines = []
    for N, adj in graphs:
        total = 0
        seen = 0
        for s in range(N):
            if adj[s] and not (seen >> s) & 1:
                c = solve_component(adj, N, s)
                total += c
                # mark component seen
                stack = [s]
                while stack:
                    x = stack.pop()
                    if (seen >> x) & 1:
                        continue
                    seen |= 1 << x
                    m = adj[x] & ~seen
                    while m:
                        b = m & -m
                        m ^= b
                        stack.append(b.bit_length() - 1)
        out_lines.append(str(total))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name + ".out"), "w") as f:
        f.write("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main()
