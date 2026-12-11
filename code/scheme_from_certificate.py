"""Build an explicit finite joint signal law from an accepted certificate of the exact test,
following the proof of the strict support lemma (forward prefix, reverse prefix, interpolation
blocks), then compute its smallest equilibrium directly and compare with the target.

Returns a dict with the number of labels per player and the verdict, or None if too large.
"""
from fractions import Fraction as F
from three_tests import support_test
from equilibrium import smallest_equilibrium, ordered_gains


def construct(game, law, wit, max_blocks=250):
    n = game.n
    rays = {r['id']: r for r in wit['rays']}
    R = sorted(wit['R'])
    q = {rid: wit['point'][rid] for rid in R}
    assert all(q[r] > 0 for r in R)
    m0 = {}
    m1 = {}
    for (t, A), v in law.items():
        if v:
            m0[(0, t, A, 0)] = m0.get((0, t, A, 0), 0) + v
            m1[(0, t, A, A)] = m1.get((0, t, A, A), 0) + v
    start = set(m0)
    end = set(m1)
    fsteps, rsteps = [], []
    fr = support_test(wit['rays'], set(R), start, 0, False, fsteps)
    rr = support_test(wit['rays'], set(R), end, 0, True, rsteps)
    assert fr == set(R) and rr == set(R)
    cnt = {r: 0 for r in R}
    for rid, sid in fsteps + rsteps:
        cnt[rid] += 1
        if sid != rid:
            cnt[sid] += 1
    used = {r: F(0) for r in R}
    batches = []  # (player, {(src,dst): amount})

    def combo(rid, sid, a):
        flows = {}
        for x in ([rid] if rid == sid else [rid, sid]):
            for s, d, w in rays[x]['edges']:
                flows[(s, d)] = flows.get((s, d), 0) + a * w
        return flows

    m = dict(m0)
    for rid, sid in fsteps:
        unit = combo(rid, sid, F(1))
        a = min(q[rid] / (3 * cnt[rid]), q[sid] / (3 * cnt[sid]))
        for (s, d), w in unit.items():
            a = min(a, m.get(s, 0) / (2 * w * len(unit)))
        assert a > 0
        flows = {e: a * w for e, w in unit.items()}
        for (s, d), x in flows.items():
            m[s] -= x
            assert m[s] > 0
            m[d] = m.get(d, 0) + x
        used[rid] += a
        if sid != rid:
            used[sid] += a
        batches.append((rays[rid]['player'], flows))
    mf = m
    m = dict(m1)
    rbatches = []
    for rid, sid in rsteps:
        unit = combo(rid, sid, F(1))
        a = min(q[rid] / (3 * cnt[rid]), q[sid] / (3 * cnt[sid]))
        for (s, d), w in unit.items():
            a = min(a, m.get(d, 0) / (2 * w * len(unit)))
        assert a > 0
        flows = {e: a * w for e, w in unit.items()}
        for (s, d), x in flows.items():
            m[d] -= x
            assert m[d] > 0
            m[s] = m.get(s, 0) + x
        used[rid] += a
        if sid != rid:
            used[sid] += a
        rbatches.append((rays[rid]['player'], flows))
    mr = m
    qq = {r: q[r] - used[r] for r in R}
    assert all(v > 0 for v in qq.values())
    # balance check m'1 - m'0 = sum C q'
    net = {}
    for p, v in mf.items():
        net[p] = net.get(p, 0) - v
    for p, v in mr.items():
        net[p] = net.get(p, 0) + v
    W = {}
    for r in R:
        for s, d, w in rays[r]['edges']:
            net[s] = net.get(s, 0) + qq[r] * w
            net[d] = net.get(d, 0) - qq[r] * w
            W[s] = W.get(s, 0) + qq[r] * w
    assert all(v == 0 for v in net.values()), 'balance fails'
    ratio = max((W[p] / min(mf.get(p, 0), mr.get(p, 0)) for p in W), default=F(0))
    N = int(ratio) + 1
    if N > max_blocks:
        return dict(ok=None, N=N, reason='too many blocks')
    players = sorted({rays[r]['player'] for r in R})
    for _ in range(N):
        for i in players:
            flows = {}
            for r in R:
                if rays[r]['player'] != i:
                    continue
                for s, d, w in rays[r]['edges']:
                    flows[(s, d)] = flows.get((s, d), 0) + qq[r] * w / N
            batches.append((i, flows))
    for b in reversed(rbatches):
        batches.append(b)
    # label tracking
    content = {}
    for (c, t, A, S), v in m0.items():
        content[(c, t, A, S)] = {(None,) * n: v}
    for k, (i, flows) in enumerate(batches):
        moves = []
        for (s, d), x in flows.items():
            if x == 0:
                continue
            here = content.get(s, {})
            tot = sum(here.values())
            assert x <= tot, 'illegal batch'
            f = x / tot
            for pt, v in here.items():
                moves.append((s, d, pt, v * f))
        for s, d, pt, mv in moves:
            content[s][pt] -= mv
            if content[s][pt] == 0:
                del content[s][pt]
            npt = list(pt)
            assert npt[i] is None
            npt[i] = k
            npt = tuple(npt)
            dd = content.setdefault(d, {})
            dd[npt] = dd.get(npt, 0) + mv
    atoms = []
    for (c, t, A, S), here in content.items():
        for pt, v in here.items():
            if v == 0:
                continue
            assert S == A, 'mass left below its final set'
            atoms.append((t, tuple('lo' if x is None else x for x in pt), v))
    order = [(i, k) for k, (i, _) in enumerate(batches)]
    og = ordered_gains(n, game.gain, atoms, order)
    strict_ok = all(og.get(typ, 0) > 0 for typ in order if typ in og)
    got, active = smallest_equilibrium(n, game.gain, atoms)
    got = {p: v for p, v in got.items() if v}
    tgt = {p: v for p, v in law.items() if v}
    labels = [len({a[1][i] for a in atoms}) for i in range(n)]
    return dict(ok=(got == tgt), strict_ok=strict_ok, N=N, labels=labels,
                batches=len(batches), atoms=len(atoms))
