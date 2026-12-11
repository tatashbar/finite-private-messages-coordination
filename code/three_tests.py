"""The three tests of the note, re-implemented from the text (Sections 4-6), exact arithmetic.

Game: n players, states list, prior dict state->Fraction, gain(i, S, theta) with S a bitmask
of opponents who have adopted (S never contains i).  A law is a dict (theta, A)->mass,
A a bitmask of adopters.

Transport (Section 4): places (copy, theta, A, S) with S subset of A.  An i-edge moves mass
from S to S|i (i in A, not in S) with gain d_i(S, theta).  Rays per player and copy:
  * unit singleton on an edge of nonnegative gain (a 'positive singleton' if gain > 0),
  * for e positive and f negative: -c_f on e and c_e on f,
normalised to total mass one.

Support tests (Section 5): forward from the positive initial places, a ray of player i is
recorded when its inputs are marked and some positive singleton of player i in the strict
copy is enabled; both must be in R; record both, mark outputs.  Reverse: same with inputs and
outputs swapped, starting from the final marking.

Pruning (Section 6): maximal support of (nu, q) in the linear system; keep the rays recorded in
both tests; repeat until stable.
"""
from fractions import Fraction as F
from itertools import product
from exact_lp import Model, Infeasible


class Game:
    def __init__(self, n, states, prior, gain):
        self.n = n
        self.states = list(states)
        self.prior = {t: F(prior[t]) for t in self.states}
        self.gain = gain
        self.profiles = [(t, A) for t in self.states for A in range(1 << n)]
        # monotonicity check
        for t in self.states:
            for i in range(n):
                for S in range(1 << n):
                    if S >> i & 1:
                        continue
                    for j in range(n):
                        if j != i and not S >> j & 1:
                            assert F(gain(i, S, t)) <= F(gain(i, S | 1 << j, t)), 'not supermodular'


def places_of(game, copy, profiles):
    out = []
    for t, A in profiles:
        S = A
        while True:  # all subsets of A
            out.append((copy, t, A, S))
            if S == 0:
                break
            S = (S - 1) & A
    return out


def rays_of(game, copy, profiles):
    """List of rays: dict with player, copy, pos (positive singleton), edges [(src,dst,w)]."""
    rays = []
    for i in range(game.n):
        edges = []
        for t, A in profiles:
            if not A >> i & 1:
                continue
            S = A & ~(1 << i)
            sub = S
            while True:
                c = F(game.gain(i, sub, t))
                edges.append(((copy, t, A, sub), (copy, t, A, sub | 1 << i), c))
                if sub == 0:
                    break
                sub = (sub - 1) & S
        for src, dst, c in edges:
            if c >= 0:
                rays.append(dict(player=i, copy=copy, pos=c > 0, gain=c,
                                 edges=[(src, dst, F(1))]))
        for e in edges:
            if e[2] <= 0:
                continue
            for f in edges:
                if f[2] >= 0:
                    continue
                we, wf = -f[2], e[2]
                tot = we + wf
                rays.append(dict(player=i, copy=copy, pos=False, gain=F(0),
                                 edges=[(e[0], e[1], we / tot), (f[0], f[1], wf / tot)]))
    return rays


def build(game, copies):
    """copies: list of target laws (dict) or None (free law)."""
    places = []
    rays = []
    for c, law in enumerate(copies):
        # A fixed copy needs places only on its positive profiles: mass of a zero profile
        # starts and ends at zero and edges only go upward, so every flow there is zero.
        profs = [p for p in game.profiles if law is None or law.get(p, 0) > 0]
        places += places_of(game, c, profs)
        rays += rays_of(game, c, profs)
    for k, r in enumerate(rays):
        r['id'] = ('ray', k)
    return places, rays


def linear_system(game, copies, places, rays, allowed, nu_zero=None):
    """Model with variables ('nu',c,t,A) and ('ray',k); returns Model."""
    M = Model()
    n = game.n
    for c, law in enumerate(copies):
        for t in game.states:
            M.add({('nu', c, t, A): 1 for A in range(1 << n)}, '=', game.prior[t])
        if law is not None:
            for t, A in game.profiles:
                M.add({('nu', c, t, A): 1}, '=', law.get((t, A), 0))
        if nu_zero is not None:
            for t, A in game.profiles:
                if (t, A) in nu_zero[c]:
                    M.add({('nu', c, t, A): 1}, '=', 0)
        for i in range(n):  # lower obedience (1)
            M.add({('nu', c, t, A): F(game.gain(i, A, t)) for t, A in game.profiles
                   if not A >> i & 1}, '<=', 0)
    flow = {p: {} for p in places}
    for r in rays:
        if r['id'] not in allowed:
            continue
        for src, dst, w in r['edges']:
            flow[src][r['id']] = flow[src].get(r['id'], 0) - w
            flow[dst][r['id']] = flow[dst].get(r['id'], 0) + w
    for p in places:
        c, t, A, S = p
        coefs = dict(flow[p])
        key = ('nu', c, t, A)
        # m1 - m0 = sum C q :  sum C q + m0 - m1 = 0
        if S == 0:
            coefs[key] = coefs.get(key, 0) + 1
        if S == A:
            coefs[key] = coefs.get(key, 0) - 1
        M.add(coefs, '=', 0)
    for rid in allowed:
        M.var(rid)
    for c in range(len(copies)):
        for t, A in game.profiles:
            M.var(('nu', c, t, A))
    return M


def support_test(rays, R, init_marks, strict_copy, reverse, record_order=None):
    """Return set of recorded ray ids.  record_order (list) gets (ray, sponsor) pairs."""
    marks = set(init_marks)
    recorded = set()
    byid = {r['id']: r for r in rays}
    Rl = [byid[x] for x in sorted(R)]
    changed = True
    while changed:
        changed = False
        def ins(r):
            return [(d if reverse else s) for s, d, w in r['edges'] if w > 0]
        def outs(r):
            return [(s if reverse else d) for s, d, w in r['edges'] if w > 0]
        enabled = [r for r in Rl if all(p in marks for p in ins(r))]
        sponsors = {}
        for r in enabled:
            if r['copy'] == strict_copy and r['pos']:
                sponsors.setdefault(r['player'], r)
        for r in enabled:
            if r['id'] in recorded:
                continue
            sp = sponsors.get(r['player'])
            if sp is None:
                continue
            recorded.add(r['id'])
            recorded.add(sp['id'])
            for p in outs(r) + outs(sp):
                marks.add(p)
            if record_order is not None:
                record_order.append((r['id'], sp['id']))
            changed = True
    return recorded


def prune(game, copies, strict_copy, nu_zero=None, verbose=False):
    """Returns None (reject) or dict with point, ray support, nu support."""
    places, rays = build(game, copies)
    allowed = {r['id'] for r in rays}
    passes = 0
    while True:
        passes += 1
        M = linear_system(game, copies, places, rays, allowed, nu_zero)
        targets = sorted(allowed) + [('nu', c, t, A) for c in range(len(copies))
                                     for t, A in game.profiles]
        try:
            point, sup = M.max_support(targets)
        except Infeasible:
            return None
        R = {x for x in sup if x[0] == 'ray'}
        nus = {x for x in sup if x[0] == 'nu'}
        start = {(c, t, A, 0) for (_, c, t, A) in nus}
        end = {(c, t, A, A) for (_, c, t, A) in nus}
        fwd = support_test(rays, R, start, strict_copy, False)
        rev = support_test(rays, R, end, strict_copy, True)
        keep = fwd & rev
        if verbose:
            print('pass', passes, len(R), len(fwd), len(rev))
        if keep == R:
            return dict(point=point, R=R, nu=nus, rays=rays, places=places, passes=passes)
        assert keep < R
        allowed = keep


def check_law(game, law):
    assert all(v >= 0 for v in law.values())
    for t in game.states:
        assert sum(law.get((t, A), 0) for A in range(1 << game.n)) == game.prior[t]


def test_E(game, law):
    check_law(game, law)
    return prune(game, [law], 0)


def test_B(game, law):
    check_law(game, law)
    return prune(game, [law, None], 1)


_top_cache = {}


def top_witness(game, key=None):
    if key is not None and key in _top_cache:
        return _top_cache[key]
    w = prune(game, [None], 0)
    assert w is not None
    if key is not None:
        _top_cache[key] = w
    return w


def test_L(game, law, key=None):
    check_law(game, law)
    top = top_witness(game, key)
    places, rays = top['places'], top['rays']
    zero = {(t, A) for t, A in game.profiles if ('nu', 0, t, A) not in top['nu']}
    M = linear_system(game, [law], places, rays, top['R'], [zero])
    try:
        M.feasible_point()
        return True
    except Infeasible:
        return False


def tests(game, law, key=None):
    return (test_E(game, law) is not None, test_B(game, law) is not None,
            test_L(game, law, key))
