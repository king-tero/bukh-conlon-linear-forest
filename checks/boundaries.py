"""Exact finite tests for density two, low density, and the path joins."""

import json
from collections import Counter
from itertools import product


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def connected(tree):
    parts = []
    for mask in range(1, 1 << len(tree)):
        group = {i for i in range(len(tree)) if mask & (1 << i)}
        if sum(len(tree[i] & group) for i in group) == 2 * (len(group) - 1):
            parts.append(group)
    return parts


def two(tree, edges, parts, stats):
    for bits in product((0, 1), repeat=len(edges)):
        out = [set() for _ in tree]
        for edge, bit in zip(edges, bits, strict=True):
            out[edge[bit]].add(edge[1 - bit])
        roots = [2 - len(s) for s in out]
        if any(r < 0 or (not r and len(tree[v]) != 2) for v, r in enumerate(roots)):
            continue
        stats["orientations"] += 1
        sources = {v for v, r in enumerate(roots) if not r}
        sinks = {v for v, r in enumerate(roots) if r == 2}
        require(sum(roots) == len(tree) + 1, "total roots")
        for subset in parts:
            weight = sum(roots[v] - 1 for v in subset)
            lost = sum(len(out[v] - subset) for v in subset)
            require(weight + lost == 1, "balance with restored roots")
            for v in subset:
                arrows = out[v] - subset
                if len(arrows) > 1:
                    require(v in sources, "repeated outgoing tail")
                require(not (arrows & sources), "no reference at a head")
                if len(tree[v] - subset) > 1 and len(arrows) <= 1:
                    stats["shared_tails"] += 1
            stats["restorations"] += 1
        for mask in range(1, 1 << len(sources)):
            selected = {v for i, v in enumerate(sorted(sources)) if mask & (1 << i)}
            reach = set(selected)
            for _ in tree:
                reach.update(set().union(*(out[v] for v in reach)))
            require(len(reach & sinks) >= len(selected), "Hall")
            stats["hall_subsets"] += 1


def seed_paths(tree, bases):
    paths = []
    for u in sorted(bases):
        for v in tree[u]:
            prev, length = u, 1
            while v not in bases:
                prev, v = v, next(iter(tree[v] - {prev}))
                length += 1
            if u < v:
                paths.append((u, v, length))
    return paths


def forest(bases, paths, classes, stats):
    # Contract lengths 1 and B-to-B lengths 2. The two possible host
    # correspondences are tested separately, including the isolated bases.
    components = {v: {v} for v in bases}
    for u, v, length in paths:
        if length == 1 or (length == 2 and classes[u] == 1):
            component = components[u] | components[v]
            for x in component:
                components[x] = component
        else:
            spare = length - 2 - classes[u] - classes[v]
            require(spare >= 0 and spare % 2 == 0, "arm split")
    for group in {frozenset(g) for g in components.values()}:
        require(sum(classes[v] == 0 for v in group) <= 1, "two retained roots")
        stats["contracted_components"] += 1


def low(tree, parts, classes, stats):
    n = len(tree)
    optional = [v for v in range(n) if len(tree[v]) == 2]
    for bits in product((0, 1), repeat=len(optional)):
        bases = set(range(n)) - {v for v, b in zip(optional, bits, strict=True) if b}
        den = len(bases) - 1  # D0 = n / den
        if 2 * den > n:
            continue
        if any(den * len(g) < n * (len(g & bases) - 1) for g in parts):
            continue
        stats["low_trees"] += 1
        paths = seed_paths(tree, bases)
        require(len(paths) == den, "seed order")
        for _, _, length in paths:
            require(abs(den * length - n) <= den, "length range")
        forest(bases, paths, classes, stats)
        forest(bases, paths, [1 - x for x in classes], stats)
        for g in parts:
            if len(g & bases) < 2:
                continue
            if not all(v in bases or len(tree[v] & g) == 2 for v in g):
                continue
            sub = [(u, v, L) for u, v, L in paths if u in g and v in g]
            require(len(sub) == len(g & bases) - 1, "subtree count")
            require(
                max(L for _, _, L in sub) - min(L for _, _, L in sub) <= 2,
                "length spread",
            )
            stats["retained_seeds"] += 1


def joins(stats):
    for longest in range(1, 101):
        for leaf in range(max(1, longest - 2), longest + 1):
            for start in range(3, longest):
                ell, bases = leaf + 1, 1
                if start % 2:
                    j = ell - (ell + 1) % 2
                elif start < ell:
                    j = ell - 1 - (ell - 1) % 2
                else:
                    j, ell, bases = start, longest, 2
                h = 2 * j - ell - bases
                require(start <= j <= min(ell, longest + 2), "extension range")
                require((j - start) % 2 == 0, "extension parity")
                require(h >= 1 and h + bases + ell - j == j, "central walk")
                require(j % 2 or j < ell, "prescribed even join")
                stats["pendant_joins"] += 1


def main():
    stats = Counter()
    joins(stats)
    for n in range(2, 9):
        # All increasing parent lists, hence some labelling of every tree.
        for parents in product(*(range(v) for v in range(1, n))):
            tree = [set() for _ in range(n)]
            classes = [0] * n
            edges = list(enumerate(parents, 1))
            for x, y in edges:
                tree[x].add(y)
                tree[y].add(x)
                classes[x] = 1 - classes[y]
            parts = connected(tree)
            if n <= 7:
                two(tree, edges, parts, stats)
            low(tree, parts, classes, stats)
            stats["parent_lists"] += 1
    print(json.dumps(dict(stats), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
