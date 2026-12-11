"""Random comparison of the three tests (three_tests.py, written from the text) with brute-force
ground truth (small_case_search.py) and with laws of explicit random schemes (equilibrium.py).

usage: python3 -I random_comparison.py SEED COUNT OUTFILE
Kinds of target:
  A  law of a random explicit scheme with K in {1,2,3} labels   (in E by construction)
  B  law of a random explicit scheme with K in {4,5} labels     (in E by construction)
  C  kind-A law with some mass moved inside one state           (unknown)
  D  random law                                                 (unknown)
  E  coordination family: states G (adoption good for at least one player), B (gain < 0
     against low, > 0 against high), C (bad); random high/low split per state  (unknown)
usage with a fourth argument KINDS (e.g. E) restricts the kinds used.
Flags: COUNTEREXAMPLE if a law known to be in E (by scheme or brute force) is rejected by the
E test, or a brute-force B_3 member is rejected by the B test, or E/B/L verdicts are not
nested.  UNDECIDED if the E test accepts and brute force finds no scheme with <= 3 labels;
then an explicit scheme is built from the certificate (scheme_from_certificate.py) and checked.
"""
import os
import random
import sys
import time
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from three_tests import Game, test_E, test_B, test_L
from small_case_search import brute_E, brute_B
from equilibrium import smallest_equilibrium
from scheme_from_certificate import construct


def rand_game(rng):
    ns = rng.choice([2, 3])
    states = list(range(ns))
    w = [rng.randint(1, 4) for _ in states]
    prior = {t: F(w[t], sum(w)) for t in states}
    base = {}
    for t in states:
        for i in range(2):
            lo = rng.randint(-3, 2)
            hi = lo + rng.randint(0, 3)
            base[i, t] = (lo, hi)
    def gain(i, S, t):
        return base[i, t][1 if S else 0]
    g = Game(2, states, prior, gain)
    g.desc = {'prior': {t: str(v) for t, v in prior.items()},
              'gain d_i(low),d_i(high)': {'%d,%d' % k: v for k, v in base.items()}}
    return g


def coord_game(rng):
    w = [rng.randint(1, 4) for _ in range(3)]
    states = ['G', 'B', 'C']
    prior = {t: F(x, sum(w)) for t, x in zip(states, w)}
    base = {}
    for i in range(2):
        a = rng.randint(-1, 2)
        base[i, 'G'] = (a, a + rng.randint(0, 2))
        base[i, 'B'] = (-rng.randint(1, 3), rng.randint(1, 3))
        c = -rng.randint(1, 3)
        base[i, 'C'] = (c, c + rng.randint(0, 2))
    if all(base[i, 'G'][0] <= 0 for i in range(2)):
        base[0, 'G'] = (1, max(1, base[0, 'G'][1] + 1))
    def gain(i, S, t):
        return base[i, t][1 if S else 0]
    g = Game(2, states, prior, gain)
    g.desc = {'prior': {t: str(v) for t, v in prior.items()},
              'gain d_i(low),d_i(high)': {'%d,%s' % k: v for k, v in base.items()}}
    return g


def coord_law(rng, g):
    law = {}
    for t in g.states:
        if t == 'C':
            law[(t, 0)] = g.prior[t]
            continue
        parts = [rng.choice([0, 0, 1, 2, 3]) for _ in range(4)]
        if t == 'B':
            parts[3] += rng.randint(1, 3)
        if not any(parts):
            parts[0] = 1
        for A in range(4):
            if parts[A]:
                law[(t, A)] = g.prior[t] * F(parts[A], sum(parts))
    return law


def rand_scheme(rng, g, K):
    atoms = []
    for t in g.states:
        ws = {(a, b): (rng.randint(1, 3) if rng.random() < 0.55 else 0)
              for a in range(K) for b in range(K)}
        if not any(ws.values()):
            ws[(0, 0)] = 1
        tot = sum(ws.values())
        for (a, b), v in ws.items():
            if v:
                atoms.append((t, (a, b), g.prior[t] * F(v, tot)))
    law, _ = smallest_equilibrium(2, g.gain, atoms)
    return {p: v for p, v in law.items() if v}, atoms


def perturb(rng, g, law):
    law = dict(law)
    t = rng.choice(g.states)
    pos = [A for A in range(4) if law.get((t, A), 0) > 0]
    A = rng.choice(pos)
    B = rng.choice([x for x in range(4) if x != A])
    d = law[(t, A)] * F(rng.randint(1, 4), 4)
    law[(t, A)] -= d
    law[(t, B)] = law.get((t, B), 0) + d
    return {p: v for p, v in law.items() if v}


def rand_law(rng, g):
    law = {}
    for t in g.states:
        ws = [rng.randint(0, 3) for _ in range(4)]
        if not any(ws):
            ws[0] = 1
        for A in range(4):
            if ws[A]:
                law[(t, A)] = g.prior[t] * F(ws[A], sum(ws))
    return law


def fmt(law):
    return '{' + ', '.join('(%s,%s):%s' % (t, format(A, '02b')[::-1], v)
                           for (t, A), v in sorted(law.items())) + '}'


def main():
    seed, count, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    kinds = sys.argv[4] if len(sys.argv) > 4 else 'ABCD'
    rng = random.Random(seed)
    stats = {}
    t0 = time.time()
    with open(out, 'w') as fh:
        def say(s):
            fh.write(s + '\n'); fh.flush()
        say('# seed %d count %d ; law keys (state, adopters as bits of players 1,2)' % (seed, count))
        for case in range(count):
            kind = kinds[case % len(kinds)]
            g = coord_game(rng) if kind == 'E' else rand_game(rng)
            known_E = False
            if kind in 'AB':
                K = rng.randint(1, 3) if kind == 'A' else rng.randint(4, 5)
                law, _ = rand_scheme(rng, g, K)
                known_E = True
            elif kind == 'C':
                law, _ = rand_scheme(rng, g, rng.randint(1, 3))
                law = perturb(rng, g, law)
            elif kind == 'E':
                law = coord_law(rng, g)
            else:
                law = rand_law(rng, g)
            key = ('case', seed, case)
            wE = test_E(g, law)
            E = wE is not None
            Bv = test_B(g, law) is not None
            Lv = test_L(g, law, key)
            bE = None
            for K in (1, 2, 3):
                if brute_E(g, law, K) is not None:
                    bE = K
                    break
            bB = brute_B(g, law, 3, key) is not None
            flags = []
            if (known_E or bE) and not E:
                flags.append('COUNTEREXAMPLE_E')
            if bB and not Bv:
                flags.append('COUNTEREXAMPLE_B')
            if (E and not Bv) or (Bv and not Lv):
                flags.append('NOT_NESTED')
            if bE and not bB:
                flags.append('BRUTE_INCONSISTENT')
            cons = ''
            if E:
                try:
                    res = construct(g, law, wE)
                except AssertionError as e:
                    res = dict(ok=False, err=str(e))
                if res.get('ok') is False or res.get('strict_ok') is False:
                    flags.append('CONSTRUCTION_FAILED')
                cons = ' construct=%s' % ({k: res.get(k) for k in ('ok', 'strict_ok', 'N', 'labels', 'err') if k in res})
                if bE is None:
                    flags.append('UNDECIDED_E(<=3 labels none)')
            if Bv and not bB:
                flags.append('UNDECIDED_B(<=3 labels none)')
            tag = (kind, E, Bv, Lv, bE, bB)
            stats[tag] = stats.get(tag, 0) + 1
            say('case %d kind %s game %s target %s | test E=%s B=%s L=%s | brute minK_E=%s B_3=%s%s %s' % (
                case, kind, g.desc, fmt(law), E, Bv, Lv, bE, bB, cons, ' '.join(flags)))
        say('# summary (kind, E, B, L, brute minK_E, brute B_3): count')
        for k, v in sorted(stats.items(), key=str):
            say('#   %s: %d' % (k, v))
        say('# time %.1fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
