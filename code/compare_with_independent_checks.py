"""Compare the three verdicts of check_decisions_independently.decide ('strict', 'weak',
'equation') with the E, B, L tests as written in the text (three_tests.py) on random two-player cases.
usage: python3 -I compare_with_independent_checks.py SEED COUNT"""
import os
import random
import sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import check_decisions_independently as ic
from three_tests import test_E, test_B, test_L
from random_comparison import rand_game, rand_scheme, perturb, rand_law, fmt


def main():
    seed, count = int(sys.argv[1]), int(sys.argv[2])
    rng = random.Random(seed)
    diffs = {0: 0, 1: 0, 2: 0}
    for case in range(count):
        g = rand_game(rng)
        kind = 'ACD'[case % 3]
        if kind == 'A':
            law, _ = rand_scheme(rng, g, rng.randint(1, 3))
        elif kind == 'C':
            law = perturb(rng, g, rand_scheme(rng, g, rng.randint(1, 3))[0])
        else:
            law = rand_law(rng, g)
        pay = [tuple(tuple(g.gain(i, m & ~(1 << i), t) for m in range(4)) for i in range(2))
               for t in g.states]
        prior = tuple(g.prior[t] for t in g.states)
        theirs = tuple(ic.decide(pay, prior, dict(law), mode)[0] for mode in ('strict', 'weak', 'equation'))
        mine = (test_E(g, law) is not None, test_B(g, law) is not None, test_L(g, law))
        for k in range(3):
            diffs[k] += theirs[k] != mine[k]
        print('case %d kind %s game %s target %s | independent_check %s | text tests %s %s' % (
            case, kind, g.desc, fmt(law), theirs, mine, 'AGREE' if theirs == mine else 'DIFFER'), flush=True)
    print('differences (E/strict, B/weak, L/equation):', diffs)


if __name__ == '__main__':
    main()
