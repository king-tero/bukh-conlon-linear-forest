"""Small nonregular hosts for the posterior law and the part-size estimates."""

import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, product

V = range(4)
PAIRS = list(combinations(V, 2))


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def posterior(rows, cols, stats):
    for b in V:
        recovered = Counter()
        uniform = Counter()
        for g in V:
            pool = rows[b] & rows[g]
            if not pool:
                continue
            # The factor 1/deg(b) is common to every term for the fixed b.
            walks = {x: Fraction(1, len(cols[x])) for x in pool}
            total = sum(walks.values())
            conditional = {x: w / total for x, w in walks.items()}
            require(sum(conditional.values()) == 1, "posterior normalisation")
            for x, f in product(pool, repeat=2):
                pair = walks[x] * conditional[f]
                require(pair == walks[f] * conditional[x], "posterior symmetry")
                recovered[f] += pair
                uniform[f] += walks[x] / len(pool)
            stats["posterior_pools"] += 1
        require(recovered == Counter(rows[b]), "changed label marginal")
        if uniform != recovered:
            stats["wrong_uniform_marginals"] += 1


def partition(rows, cols, stats):
    groups = [cols[x] & cols[y] for x, y in PAIRS]
    score = {}
    left = set(V)
    while left:
        block = max((g & left for g in groups), key=len)
        require(block, "uncovered vertex")
        for v in block:
            score[v] = len(block)
        left -= block
    for t in V:
        low = {v for v in V if score[v] <= t}
        require(all(len(block & low) <= t for block in groups), "low scores")
    squares = 0
    for u, v in PAIRS:
        h = len(rows[u] & rows[v])
        squares += Fraction(h * (h - 1) // 2, max(score[u], score[v]))
    require(squares <= sum(map(len, groups)), "weighted square bound")
    stats["partitions"] += 1


def main():
    stats = Counter()
    options = [set(a) for n in (2, 3, 4) for a in combinations(V, n)]
    for rows in product(options, repeat=4):
        cols = [{i for i in V if j in rows[i]} for j in V]
        if min(map(len, cols)) < 2:
            continue
        for a, b in [(rows, cols), (cols, rows)]:
            posterior(a, b, stats)
            partition(a, b, stats)
        stats["hosts"] += 1
    require(stats["wrong_uniform_marginals"] > 0, "negative control")
    print(json.dumps(dict(stats), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
