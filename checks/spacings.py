"""Exact tests of the full and suffix estimates over all ties in finite ranges."""

import json
from collections import Counter
from itertools import groupby, pairwise, product


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def words(m, H):
    options = [range(-(-i * m // H), i * m // H + 2) for i in range(1, H)]
    yield from product(*options)


def check_placement(end, gaps, pairs, block, split, matches):
    # Coordinates are relative to the left tip, so B positions are odd.
    require(0 <= split <= end and split % 2 == 0, "split outside A")
    require(len(set(matches.values())) == len(matches), "reused denominator")
    require(all(z in gaps and z % 2 for z in matches), "matched a non-B gap")
    for x in pairs:
        require(x % 2 and 1 <= x < end, "misplaced pair")
        require(x not in gaps and x - 1 not in gaps, "pair at a gap")
    require(all(x + 1 < y for x, y in pairwise(pairs)), "overlapping pairs")
    if block:
        require(pairs[-1] == end - block + 2, "wrong terminal pair")
        require(all(x <= end - block for x in pairs[:-1]), "terminal overlap")
        require((end - 2 in gaps) == (block == 5), "terminal type")
    else:
        require(pairs[-1] < end - 1, "reversed tip overlaps a pair")
    for z, x in matches.items():
        require(x in pairs and (split < z < x or x < z < split), "bad comparison")


def budgets(
    m, H, end, gaps, pairs, matches, stats, *, reverse=False, price=None, p=0, high=None
):
    # D exponents are multiplied by H, plus a factor two at theta = 1/2.
    # price/H is the exponent per unmatched B gap. In the high alternative
    # one unused denominator saves epsilon at the final cut.
    def cost(first, later, exposed, e, h):
        remaining = [z for z in gaps if z % 2 and z > first]
        used = [matches[z] for z in remaining if z in matches]
        require(all(x >= first for x in used), "denominator outside counted part")
        u = len(remaining) - len(used)
        saving = 0
        if high is not None and first == high[0]:
            require(first not in used, "used high denominator twice")
            saving = high[1]
        power = 2 * (e - later * H + (H if price is None else price) * u - saving)
        if exposed and reverse and 3 * m > 7 * H:
            a = m - 2 * H
            require(p == 2 and 2 * a < H and price == H - 2 * a, "short range")
            if later:
                require(u <= 2 * later and power <= 2 * (H - 3 * a), "earlier cut")
                stats["short_p2_earlier"] += 1
            else:
                require(u == 0 and h == 2 and end - first == 5, "last two gaps")
                require(e == H - 2 * a, "last cut exponent")
                stats["short_p2_last"] += 1
        if reverse:
            power += m - 3 * H
        require(power <= 0, "positive D exponent")
        require(2 * (h + p * u) > int(reverse), "missing positive xi exponent")
        stats["unmatched_in_bounds"] += u
        if exposed:
            stats["suffix_bounds"] += 1
            if power == 0:
                stats["suffix_equalities"] += 1
        else:
            stats["full_bounds"] += 1

    ell = len(gaps)
    cost(-1, len(pairs), False, H * (end + 1) - m * (ell + 1), ell + 1)
    for i, x in enumerate(pairs):
        if i == len(pairs) - 1 and not reverse:
            continue
        h = sum(z > x for z in gaps)
        cost(x, len(pairs) - i - 1, True, H * (end - x) - m * h, h)


def short(m, H, end, gaps, stats):
    a = m - 2 * H
    p = (H - 1) // a
    beta = H - p * a
    runs = [list(group) for _, group in groupby(gaps, lambda z: z % 2)]
    limit = p + 1 + (H % a == 0)
    require(all(p <= len(run) <= limit for run in runs), "run length")
    require(gaps[0] == 2 and end - gaps[-1] == 2, "two terminal marks")
    require(len(runs) % 2 and len(runs) >= 3, "end classes")
    if len(runs[0]) > p or len(runs[-1]) > p:
        q = max(len(runs[0]), len(runs[-1]))
        require(H - q * a <= 0, "insufficient end obstruction")
        stats["excluded_long_end_run"] += 1
        return
    pairs = [run[0] - 1 for run in runs[::2]]
    B = runs[1::2]
    if 2 * a == H and len(B[-1]) == 3:
        stats["split_Q_5_over_2"] += 1
        split = B[-1][1] + 1
        require(
            split not in gaps and pairs[-2] < split < pairs[-1] - 1,
            "extra split location",
        )
        matches = {group[0]: x for group, x in zip(B, pairs[:-1], strict=True)}
        matches[B[-1][-1]] = pairs[-1]
    else:
        split = 0
        matches = {group[0]: x for group, x in zip(B, pairs[1:], strict=True)}
    check_placement(end, gaps, pairs, 0 if p >= 2 else 5, split, matches)
    budgets(m, H, end, gaps, pairs, matches, stats, reverse=p >= 2, price=beta, p=p)


def grouped(gaps):
    atoms = []
    for z in gaps:
        if atoms and z - atoms[-1][-1] == 2:
            require(len(atoms[-1]) == 1, "overlapping drops")
            atoms[-1].append(z)
        else:
            atoms.append([z])
    groups = []
    for atom in atoms:
        if groups and atom[0] % 2 == 1 and atom[0] - groups[-1][-1] == 3:
            groups[-1].extend(atom)
        else:
            groups.append(atom)
    return groups


def forward_pairs(groups):
    return [group[0] - 1 - group[0] % 2 for group in groups]


def long(m, H, left, end, gaps, stats):
    if gaps[0] == 2 or end - gaps[-1] == 2:
        require(m >= 3 * H, "wrong terminal obstruction")
        stats["excluded_third_gap"] += 1
        return
    groups = grouped(gaps)
    last = gaps[-1]
    terminal = end - 1
    eps = (end - last + 1) * H - m
    special = last % 2 and len(groups[-1]) == 1 and eps > 0
    if m == 3 * H or (m % H == 0 and special):
        if m == 3 * H:
            require(
                (left + gaps[0]) % 3 == 1 and (left + last) % 3 == 0, "endpoint bits"
            )
            require(gaps[0] == end - last == 3, "Q=3 terminal spacing")
            require(max(sum(z % 2 for z in g) for g in groups) <= 2, "too many B gaps")
            stats["split_Q_3"] += 1
        else:
            require(eps == H and (m // H) % 2, "odd exception")
            stats["split_odd_integer"] += 1
            if len(groups) == 1:
                stats["odd_no_predecessor"] += 1
                groups = []
            else:
                groups = groups[:-2] + [groups[-2] + groups[-1]]
        split = last - 1
        pairs = forward_pairs(groups) + [terminal]
        require(all(x < split for x in pairs[:-1]), "pair beyond split")
        matches = {last: terminal}
        for group, x in zip(groups, pairs[:-1], strict=True):
            choices = [z for z in group if z % 2 and z != last]
            if choices:
                matches[choices[0]] = x
        check_placement(end, gaps, pairs, 3, split, matches)
        budgets(m, H, end, gaps, pairs, matches, stats)
        return

    require(all(sum(z % 2 for z in g) <= 1 for g in groups), "two B gaps")
    pairs = forward_pairs(groups) + [terminal]
    matches = {z: x for g, x in zip(groups, pairs[1:], strict=True) for z in g if z % 2}
    check_placement(end, gaps, pairs, 3, 0, matches)
    high = (pairs[-2], eps) if special else None
    budgets(m, H, end, gaps, pairs, matches, stats, high=high)
    if not special:
        return
    require(0 < eps < H, "fractional epsilon")
    stats["nonintegral_last_run"] += 1
    q = 0
    for z in reversed(gaps):
        if z % 2 == 0:
            break
        q += 1
    require(q >= 1 and q * eps <= H, "run saving")
    require(end - gaps[-q] == q * (end - last + 1) - 1, "run distance")
    if q == len(gaps):
        pairs = [terminal]
        matches = {last: terminal}
    else:
        z = gaps[-q - 1]
        require(gaps[-q] - z == end - last, "change of class")
        prior = [group for group in groups if group[0] < z]
        pairs = forward_pairs(prior) + [z - 1, terminal]
        matches = {
            v: x for g, x in zip(prior, pairs[1:-1], strict=True) for v in g if v % 2
        }
        matches[last] = terminal
    check_placement(end, gaps, pairs, 3, 0, matches)
    budgets(m, H, end, gaps, pairs, matches, stats, price=eps)


def run(m, H, stats):
    for global_gaps in words(m, H):
        stats["words"] += 1
        require(
            all(i * m <= z * H <= i * m + H for i, z in enumerate(global_gaps, 1)),
            "brackets",
        )
        if m % H:
            require(
                all(abs((y - x) * H - m) < H for x, y in pairwise(global_gaps)),
                "nonintegral distances",
            )
        forbidden = set(global_gaps)
        for left in range(1, m):
            if left in forbidden or left + 1 in forbidden:
                continue
            for right in range(left + 2, m + 1, 2):
                if right in forbidden or right - 1 in forbidden:
                    continue
                gaps = [z - left for z in global_gaps if left < z < right]
                if not any(z % 2 for z in gaps):
                    continue
                stats["intervals"] += 1
                end = right - left
                try:
                    require((end + 1) * H <= (len(gaps) + 1) * m, "interval balance")
                    if m < 3 * H:
                        short(m, H, end, gaps, stats)
                    else:
                        long(m, H, left, end, gaps, stats)
                except ValueError as error:
                    raise ValueError(
                        f"{m=}, {H=}, {global_gaps=}, {left=}, {right=}"
                    ) from error


def main():
    stats = Counter()
    for H in range(2, 21):
        for m in range(2 * H + 1, (6 if H <= 12 else 3) * H):
            if m % H:
                run(m, H, stats)
    for q in range(3, 9):
        for H in range(2, 12 if q == 3 else 9):
            run(q * H, H, stats)
    print(json.dumps(dict(stats), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
