#!/usr/bin/env python3
"""Independent exact fixture check for finite private-type implementation.

Uses Fraction basic-solution enumeration on small fixed-law fixtures. This is
a fixture checker, not the polynomial-time implementation of the paper.
Uses no solver, dependencies or floating-point tolerances.
"""
from fractions import Fraction as F
from itertools import combinations


def solve(columns, target):
    """Solve exactly if columns are linearly independent and span target."""
    if not columns:
        return () if not any(target) else None
    a = [list(row) for row in zip(*columns, target)]
    k = len(columns)
    for j in range(k):
        i = next((i for i in range(j, len(a)) if a[i][j]), None)
        if i is None:
            return None
        a[j], a[i] = a[i], a[j]
        d = a[j][j]
        a[j] = [x / d for x in a[j]]
        for i, row in enumerate(a):
            if i != j and row[j]:
                d = row[j]
                a[i] = [x - d * y for x, y in zip(row, a[j])]
    if any(row[-1] for row in a[k:]):
        return None
    return tuple(row[-1] for row in a[:k])


def active_set(pay, prior):
    """Seedable actors by top monotone positive-gain closure."""
    n = len(pay[0])
    mask = 0
    while True:
        new = mask
        for i in range(n):
            if not (mask >> i & 1) and any(
                p and table[i][mask] > 0 for p, table in zip(prior, pay)
            ):
                new |= 1 << i
        if new == mask:
            return mask
        mask = new


def lattice(pay, law, allowed_actors):
    places = []
    for state, a in sorted(law):
        if law[state, a]:
            places.extend((state, a, s) for s in range(a + 1) if s & ~a == 0)
    ids = {p: j for j, p in enumerate(places)}
    start = [F(law[t, a]) if s == 0 else F() for t, a, s in places]
    end = [F(law[t, a]) if s == a else F() for t, a, s in places]
    actor_edges = [[] for _ in pay[0]]
    for idx, (t, a, s) in enumerate(places):
        for i in range(len(actor_edges)):
            one = 1 << i
            if allowed_actors & one and a & one and not (s & one):
                actor_edges[i].append((idx, ids[t, a, s | one], F(pay[t][i][s])))
    rays = []
    for i, edges in enumerate(actor_edges):
        def add(spec):
            pre, post = {}, {}
            profit = F()
            for (o, d, gain), mult in spec:
                pre[o] = pre.get(o, 0) + mult
                post[d] = post.get(d, 0) + mult
                profit += gain * mult
            rays.append((i, dict(pre), dict(post), profit > 0))
        for e in edges:
            if e[2] >= 0:
                add([(e, F(1))])
        for e in edges:
            for f in edges:
                if e[2] > 0 > f[2]:
                    add([(e, -f[2]), (f, e[2])])
    return places, start, end, rays


def max_support(columns, target, ids):
    # Every column increases the total cardinality-weighted mass by a
    # strictly positive amount. Therefore the nonnegative feasible polytope
    # here is bounded; a coordinate positive anywhere is positive at a vertex.
    feasible = not any(target)
    supported = set()
    rank_bound = min(len(target), len(ids))
    for k in range(1, rank_bound + 1):
        for chart in combinations(ids, k):
            x = solve([columns[j] for j in chart], target)
            if x is not None and min(x) > 0:
                supported.update(chart)
                feasible = True
                if supported == set(ids):
                    return feasible, supported
    return feasible, supported


def qualitative(rays, ids, marking, reverse=False, strict=False):
    marked = {j for j, x in enumerate(marking) if x}
    fired = set()
    while True:
        prev = (len(marked), len(fired))
        pre, post = ((2, 1) if reverse else (1, 2))
        enabled = {j for j in ids if rays[j][pre].keys() <= marked}
        if strict:
            funded = {rays[j][0] for j in enabled if rays[j][3]}
            enabled = {j for j in enabled if rays[j][0] in funded}
        for j in enabled:
            fired.add(j)
            marked.update(rays[j][post])
        if (len(marked), len(fired)) == prev:
            return fired


def decide(pay, prior, law, mode, ignore_seedability=False):
    n = len(pay[0])
    assert all(x >= 0 for x in law.values())
    assert all(sum(m for (t, _), m in law.items() if t == i) == p
               for i, p in enumerate(prior))
    assert all(pay[t][i][s] <= pay[t][i][r]
               for t in range(len(pay)) for i in range(n)
               for s in range(1 << n) for r in range(1 << n)
               if s & ~r == 0 and not ((s | r) >> i & 1))
    # Low action obedience is a separate, indispensable linear constraint.
    if any(sum(m * pay[t][i][a] for (t, a), m in law.items()
               if not (a >> i & 1)) > 0 for i in range(n)):
        return False, []
    seed = active_set(pay, prior) if not ignore_seedability else (1 << n) - 1
    _, start, end, rays = lattice(pay, law, seed)
    target = [b - a for a, b in zip(start, end)]
    columns = [[post.get(j, F()) - pre.get(j, F()) for j in range(len(target))]
               for _, pre, post, _ in rays]
    ids = set(range(len(rays)))
    trail = []
    while True:
        feasible, sup = max_support(columns, target, ids)
        if not feasible or mode == "equation":
            return feasible, trail
        fwd = qualitative(rays, sup, start, strict=mode == "strict")
        rev = qualitative(rays, sup, end, reverse=True, strict=mode == "strict")
        trail.append((len(sup), len(fwd), len(rev)))
        if fwd == rev == sup:
            return True, trail
        ids = fwd & rev


def player(i, low, high):
    return tuple(high if mask >> (1-i) & 1 else low for mask in range(4))


def direct_two_player(pay, prior, blocks):
    """Directly compute smallest equilibrium of an actual joint signal law."""
    assert all(sum(m for u, _, _, m in blocks if u == t) == p
               for t, p in enumerate(prior))
    active = [set(), set()]
    while True:
        new = [set(x) for x in active]
        for i in range(2):
            for label in {row[i+1] for row in blocks if row[-1]} - active[i]:
                gain = sum(m * pay[t][i][(1 << (1-i)) if (b if i == 0 else a)
                                       in active[1-i] else 0]
                           for t, a, b, m in blocks if (a, b)[i] == label)
                if gain > 0:
                    new[i].add(label)
        if new == active:
            break
        active = new
    law = {}
    for t, a, b, m in blocks:
        mask = (a in active[0]) + 2 * (b in active[1])
        law[t, mask] = law.get((t, mask), F()) + m
    return law


def main():
    half = (F(1, 2), F(1, 2))
    exact_pay = [(player(0, 1, 1), player(1, -1, -1)),
                 (player(0, -1, -1), player(1, -1, 1))]
    exact_law = {(0, 1): F(1, 2), (1, 3): F(1, 4), (1, 0): F(1, 4)}
    actual = [(0, "a", "x", F(1, 2)), (1, "a", "b", F(1, 4)),
              (1, "y", "x", F(1, 4))]
    assert direct_two_player(exact_pay, half, actual) == exact_law

    bounded_pay = [(player(0, 1, 1), player(1, -1, -1)),
                   (player(0, -1, -1), player(1, -1, -1))]
    bounded_law = {(0, 1): F(1, 2), (1, 1): F(1, 2)}
    for err in (F(1, 8), F(1, 10), F(1, 100)):
        approx = [(0, "a", "x", F(1, 2)), (1, "a", "x", F(1, 2) - err),
                  (1, "z", "x", err)]
        assert direct_two_player(bounded_pay, half, approx).get((1, 0)) == err

    unbounded_pr = (F(1, 5), F(4, 5))
    unbounded_pay = [(player(0, 2, 2), player(1, -1, 2)),
                     (player(0, -2, 1), player(1, -2, 1))]
    unbounded_law = {(0, 3): F(1, 5), (1, 3): F(4, 5)}
    last_spare = F(1)
    for k in range(2, 9):
        steps, rho = 2*(k-1), 1-F(1, 4**k)
        good = [(0, 0, 1, F(1, 5))]
        bad = []
        f = F()
        for j in range(steps-1):
            f = rho * (F(2, 5)*(j < 2) + f) / 2
            a, b = (j, j+1) if j % 2 == 0 else (j+1, j)
            bad.append((1, a, b, f))
        spare = F(4, 5) - sum(r[-1] for r in bad)
        assert 0 < spare < last_spare
        last_spare = spare
        out = direct_two_player(unbounded_pay, unbounded_pr, good + bad +
                               [(1, "lo", "lo", spare)])
        assert out == {(0, 3): F(1, 5), (1, 3): F(4, 5) - spare, (1, 0): spare}

    zero_pay = [(player(0, 0, 0), player(1, 0, 0))]
    zero_law = {(0, 3): F(1)}
    assert decide(zero_pay, (F(1),), zero_law, "weak", ignore_seedability=True)[0]
    assert not decide(exact_pay, (F(3, 4), F(1, 4)),
                      {(0, 0): F(3, 4), (1, 0): F(1, 4)},
                      "equation")[0]  # Violates low obedience.

    fixtures = [
        ("exact, no common dominance", exact_pay, half, exact_law, (True, True, True)),
        ("bounded only, no common dominance", bounded_pay, half, bounded_law,
         (False, True, True)),
        ("unrestricted only, no common dominance", unbounded_pay, unbounded_pr, unbounded_law,
         (False, False, True)),
        ("unseedable zero game", zero_pay, (F(1),), zero_law, (False, False, False)),
    ]
    for name, pay, prior, law, expected in fixtures:
        assert not any(all(table[i][0] > 0 for i in range(2)) for table in pay)
        checks = [decide(pay, prior, law, mode) for mode in ("strict", "weak", "equation")]
        assert tuple(x[0] for x in checks) == expected, (name, checks)
        print(name + ": " + "/".join("YES" if x else "NO" for x in expected))
        print("  strict/weak (max support, forward, reverse):",
              checks[0][1], checks[1][1])
    print("Independent fixture check PASS")


if __name__ == "__main__":
    main()
