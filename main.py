"""Exact minimum vertex cover sizes for a batch of small undirected graphs.

Strategy, per connected component (isolated vertices never help a cover):
  * bipartite components are settled by a maximum matching (Koenig);
  * sparse components with a low-degree vertex use a maximum independent
    set branch-and-bound that always takes vertices of degree at most one
    and otherwise branches on a vertex of maximum degree;
  * everything else is a maximum clique problem on the complement graph,
    solved with a bitset branch-and-bound whose bound is a greedy coloring
    (each color class is a clique of the original graph, so the number of
    colors bounds any independent set).
The cover size of a component is its vertex count minus the size of a
maximum independent set.  Adjacency is stored as integer bitmasks, which
keeps every set operation in fast big-integer code.
"""

import os
import sys

BIT = [1 << i for i in range(64)]


def alpha_branch(adj, mask):
    """Maximum independent set size by branching (good on sparse graphs)."""

    def search(mask):
        taken = 0
        while mask:
            branch_v = -1
            branch_d = 1
            low_v = -1
            rest = mask
            while rest:
                bit = rest & -rest
                v = bit.bit_length() - 1
                rest ^= bit
                degree = (adj[v] & mask).bit_count()
                if degree <= 1:
                    low_v = v
                    break
                if degree > branch_d:
                    branch_d = degree
                    branch_v = v
            if low_v >= 0:
                # A vertex of degree at most one sits in some maximum
                # independent set, together with neither of its neighbours.
                taken += 1
                mask &= ~(adj[low_v] | BIT[low_v])
                continue
            v = branch_v
            with_v = search(mask & ~(adj[v] | BIT[v])) + 1
            without_v = search(mask & ~BIT[v])
            return taken + (with_v if with_v > without_v else without_v)
        return taken

    return search(mask)


def alpha_clique(adj, mask, n):
    """Maximum independent set size via max clique on the complement."""
    comp_adj = [mask & ~adj[v] & ~BIT[v] for v in range(n)]

    # Greedy lower bound: repeatedly take a vertex of minimum degree.
    rest = mask
    best = [0]
    while rest:
        pick = -1
        pick_d = 99
        scan = rest
        while scan:
            bit = scan & -scan
            v = bit.bit_length() - 1
            scan ^= bit
            degree = (adj[v] & rest).bit_count()
            if degree < pick_d:
                pick_d = degree
                pick = v
                if degree == 0:
                    break
        best[0] += 1
        rest &= ~(adj[pick] | BIT[pick])

    def color_sort(candidates):
        # Greedy coloring of the complement graph; the color number of a
        # vertex bounds any clique inside the prefix ending at that vertex.
        verts = []
        colors = []
        prefix = []
        color = 0
        seen = 0
        while candidates:
            color += 1
            avail = candidates
            while avail:
                bit = avail & -avail
                v = bit.bit_length() - 1
                verts.append(v)
                colors.append(color)
                prefix.append(seen)
                seen |= bit
                candidates ^= bit
                avail ^= bit
                avail &= ~comp_adj[v]
        return verts, colors, prefix

    def expand(size, verts, colors, prefix):
        for i in range(len(verts) - 1, -1, -1):
            if size + colors[i] <= best[0]:
                return
            v = verts[i]
            sub = comp_adj[v] & prefix[i]
            if sub:
                sub_verts, sub_colors, sub_prefix = color_sort(sub)
                expand(size + 1, sub_verts, sub_colors, sub_prefix)
            elif size + 1 > best[0]:
                best[0] = size + 1

    verts, colors, prefix = color_sort(mask)
    expand(0, verts, colors, prefix)
    return best[0]


def matching_cover(adj, left, n):
    """Size of a maximum matching, matching from the `left` side mask."""
    match_right = [-1] * n
    visited = [0] * n
    stamp = 0

    def augment(v):
        neighbours = adj[v]
        while neighbours:
            bit = neighbours & -neighbours
            u = bit.bit_length() - 1
            neighbours ^= bit
            if visited[u] == stamp:
                continue
            visited[u] = stamp
            if match_right[u] < 0 or augment(match_right[u]):
                match_right[u] = v
                return True
        return False

    # Starting from low-degree vertices keeps augmenting paths short.
    starts = []
    rest = left
    while rest:
        bit = rest & -rest
        starts.append(bit.bit_length() - 1)
        rest ^= bit
    starts.sort(key=lambda v: adj[v].bit_count())
    total = 0
    for v in starts:
        stamp += 1
        if augment(v):
            total += 1
    return total


def cover_size(n, adj):
    active = 0
    degree_sum = 0
    min_degree = 99
    for v in range(n):
        row = adj[v]
        if row:
            active |= BIT[v]
            degree = row.bit_count()
            degree_sum += degree
            if degree < min_degree:
                min_degree = degree
    active_count = active.bit_count()
    if active_count <= 2:
        return 1 if active_count == 2 else 0
    # Dense graphs go straight to the clique search: no component or
    # bipartiteness scan can pay for itself there.
    if degree_sum > 10 * active_count and min_degree > 2:
        return active_count - alpha_clique(adj, active, n)

    total = 0
    remaining = active
    while remaining:
        # One layered walk finds a component and tests bipartiteness.
        start = (remaining & -remaining).bit_length() - 1
        sides = [BIT[start], 0]
        seen = BIT[start]
        frontier = seen
        side = 0
        bipartite = True
        while frontier:
            neighbours = 0
            scan = frontier
            while scan:
                bit = scan & -scan
                neighbours |= adj[bit.bit_length() - 1]
                scan ^= bit
            if neighbours & sides[side]:
                bipartite = False
            fresh = neighbours & ~seen
            side ^= 1
            sides[side] |= fresh
            seen |= fresh
            frontier = fresh
            if not bipartite and seen.bit_count() * 2 > active_count:
                # One dominant non-bipartite piece: decomposition of the
                # rest cannot repay finishing the walk, and both exact
                # searches below are correct on the whole remaining mask.
                seen = remaining
                break
        component = seen
        remaining &= ~component
        size = component.bit_count()
        if size <= 2:
            total += 1 if size == 2 else 0
            continue
        if bipartite:
            left = sides[0]
            if sides[1].bit_count() < left.bit_count():
                left = sides[1]
            total += matching_cover(adj, left, n)
            continue
        if component == active:
            comp_degree_sum = degree_sum
            comp_min_degree = min_degree
        else:
            comp_degree_sum = 0
            comp_min_degree = 99
            scan = component
            while scan:
                bit = scan & -scan
                v = bit.bit_length() - 1
                scan ^= bit
                degree = adj[v].bit_count()
                comp_degree_sum += degree
                if degree < comp_min_degree:
                    comp_min_degree = degree
        if comp_degree_sum <= 6 * size and comp_min_degree <= 2:
            total += size - alpha_branch(adj, component)
        else:
            total += size - alpha_clique(adj, component, n)
    return total


def solve_batch(data):
    numbers = list(map(int, data.split()))
    if not numbers:
        return ""
    answers = []
    index = 1
    for _ in range(numbers[0]):
        n = numbers[index]
        m = numbers[index + 1]
        index += 2
        adj = [0] * n
        stop = index + 2 * m
        while index < stop:
            u = numbers[index]
            v = numbers[index + 1]
            index += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(cover_size(n, adj)))
    return "\n".join(answers) + "\n"


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [name for name in os.listdir(input_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if not names:
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))
        return
    name = names[0]
    with open(os.path.join(input_dir, name), "rb") as handle:
        result = solve_batch(handle.read())
    os.makedirs(output_dir, exist_ok=True)
    with open(os.path.join(output_dir, name[:-3] + ".out"), "w") as handle:
        handle.write(result)


if __name__ == "__main__":
    main()
