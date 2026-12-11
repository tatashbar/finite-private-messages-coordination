"""Brute-force ground truth for two players with at most K labels per player.

E_K: is the target law exactly the smallest-equilibrium law of some joint law of the state and
two private labels with at most K labels per player?
Enumeration: number of active labels k_i (labels 0..k_i-1, ordered by index without loss),
one pooled low label 'lo' if k_i < K (pooling inactive labels changes no action and keeps
nonpositive gains), and every interleaving of the two players' active labels.  For each
configuration an exact LP maximises t subject to: prior, outcome = target, gain of every
active label against the opponent labels earlier in the order >= t, gain of the low label
against the final opponent action <= 0, t <= 1.  The configuration implements the target iff
max t > 0 (then the smallest equilibrium has exactly the configured active labels; this is
re-checked by computing the smallest equilibrium of the LP solution directly).

B_K (closure of E_K): some configuration has a weak table for the target (t = 0 allowed) and a
strict table (t > 0) with free outcome; mixing gives the target in the limit, and conversely
a limit of K-label schemes freezes a configuration.  This uses the note's reduction from
limits to a weak/strict pair of tables (Section 6), checked here at the level of tables.
"""
from fractions import Fraction as F
from itertools import combinations
from exact_lp import Model, Infeasible
from equilibrium import smallest_equilibrium


def configs(K):
    for k0 in range(K + 1):
        for k1 in range(K + 1):
            L = k0 + k1
            for pos in combinations(range(L), k0):
                order = []
                c0 = c1 = 0
                for r in range(L):
                    if r in pos:
                        order.append((0, c0)); c0 += 1
                    else:
                        order.append((1, c1)); c1 += 1
                yield k0, k1, tuple(order)


def table_lp(game, K, cfg, law, mode):
    """mode 'strict': maximise t; 'weak': t = 0 feasibility.  law None = free outcome."""
    k0, k1, order = cfg
    labs = [list(range(k0)) + (['lo'] if k0 < K else []),
            list(range(k1)) + (['lo'] if k1 < K else [])]
    rank = {typ: r for r, typ in enumerate(order)}
    M = Model()
    P = lambda t, a, b: ('p', t, a, b)
    for t in game.states:
        M.add({P(t, a, b): 1 for a in labs[0] for b in labs[1]}, '=', game.prior[t])
    if law is not None:
        for t in game.states:
            for A in range(4):
                M.add({P(t, a, b): 1 for a in labs[0] for b in labs[1]
                       if ((a != 'lo') | 2 * (b != 'lo')) == A}, '=', law.get((t, A), 0))
    for i in range(2):
        for x in labs[i]:
            coefs = {}
            for t in game.states:
                for y in labs[1 - i]:
                    key = P(t, x, y) if i == 0 else P(t, y, x)
                    if x == 'lo':
                        S = (1 << (1 - i)) if y != 'lo' else 0
                    else:
                        S = (1 << (1 - i)) if (y != 'lo' and rank[(1 - i, y)] < rank[(i, x)]) else 0
                    coefs[key] = F(game.gain(i, S, t))
            if x == 'lo':
                M.add(coefs, '<=', 0)
            else:
                if mode == 'strict':
                    coefs[('t',)] = -1
                M.add(coefs, '>=', 0)
    if mode == 'strict':
        M.add({('t',): 1}, '<=', 1)
        try:
            val, x = M.maximize({('t',): 1})
        except Infeasible:
            return None
        return x if val > 0 else None
    try:
        val, x = M.feasible_point()
    except Infeasible:
        return None
    return x


def atoms_from(x):
    return [(k[1], (k[2], k[3]), v) for k, v in x.items() if k[0] == 'p' and v > 0]


def brute_E(game, law, K):
    for cfg in configs(K):
        x = table_lp(game, K, cfg, law, 'strict')
        if x is not None:
            got, _ = smallest_equilibrium(2, game.gain, atoms_from(x))
            got = {k: v for k, v in got.items() if v}
            assert got == {k: v for k, v in law.items() if v}, ('brute E check failed', cfg)
            return cfg, atoms_from(x)
    return None


_strict_cache = {}


def brute_B(game, law, K, key):
    for cfg in configs(K):
        w = table_lp(game, K, cfg, law, 'weak')
        if w is None:
            continue
        ck = (key, K, cfg)
        if ck not in _strict_cache:
            _strict_cache[ck] = table_lp(game, K, cfg, None, 'strict')
        s = _strict_cache[ck]
        if s is None:
            continue
        # verify: the mixture (1-eps) weak + eps strict has strict gains in the order, so its
        # smallest-equilibrium law tends to the target as eps -> 0; check at eps = 1/1000.
        eps = F(1, 1000)
        mix = {}
        for k, v in w.items():
            if k[0] == 'p':
                mix[k] = mix.get(k, 0) + (1 - eps) * v
        for k, v in s.items():
            if k[0] == 'p':
                mix[k] = mix.get(k, 0) + eps * v
        got, _ = smallest_equilibrium(2, game.gain, atoms_from(mix))
        tv = sum(abs(got.get(p, 0) - law.get(p, 0)) for p in set(got) | set(law)) / 2
        lim = sum(abs(eps * (sum(v for k, v in s.items() if k[0] == 'p' and k[1] == p[0]
                                 and ((k[2] != 'lo') | 2 * (k[3] != 'lo')) == p[1])
                             - law.get(p, 0))) for p in game.profiles) / 2
        assert tv <= lim, ('brute B mixture check failed', cfg, tv, lim)
        return cfg
    return None
