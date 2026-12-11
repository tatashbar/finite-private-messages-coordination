"""Compare decide_implementation.py with three_tests.py on random two-player games.
usage: python3 -I compare_with_decide_implementation.py SEED COUNT NSTATES"""
import os
import random
import sys
import time
from fractions import Fraction as F
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import decide_implementation as solver
from three_tests import test_E, test_B, test_L
from random_comparison import rand_game, rand_scheme, perturb, rand_law, fmt


def solver_tests(g, law):
    prior = dict(g.prior)
    gain = lambda t, i, A: g.gain(i, A, t)
    n = 2
    top = solver.prune(n, prior, gain, [None], 0)
    prof, places, rays = solver.model(n, prior, gain, 1)
    allowed = {x for x in top if x[0] == 'ray'}
    exact = solver.prune(n, prior, gain, [law], 0) is not None
    bounded = solver.prune(n, prior, gain, [law, None], 1) is not None
    try:
        solver.support_lp(n, prior, gain, prof, places, rays, allowed, [law], top)
        unb = True
    except ValueError:
        unb = False
    return exact, bounded, unb


def main():
    seed, count, ns = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    diff = 0
    for case in range(count):
        while True:
            g = rand_game(rng)
            if len(g.states) == ns:
                break
        kind = 'ACD'[case % 3]
        if kind == 'A':
            law, _ = rand_scheme(rng, g, rng.randint(1, 3))
        elif kind == 'C':
            law = perturb(rng, g, rand_scheme(rng, g, rng.randint(1, 3))[0])
        else:
            law = rand_law(rng, g)
        t0 = time.time()
        mine = (test_E(g, law) is not None, test_B(g, law) is not None, test_L(g, law))
        t1 = time.time()
        theirs = solver_tests(g, law)
        t2 = time.time()
        diff += mine != theirs
        print('case %d kind %s game %s target %s | three_tests %s (%.1fs) decide_implementation.py %s (%.1fs) %s' % (
            case, kind, g.desc, fmt(law), mine, t1 - t0, theirs, t2 - t1,
            'AGREE' if mine == theirs else 'DIFFER'), flush=True)
    print('cases %d, differing %d' % (count, diff))


if __name__ == '__main__':
    main()
