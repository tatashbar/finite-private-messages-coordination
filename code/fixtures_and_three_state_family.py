"""Run again the fixtures of the two programs (decide_implementation.py and check_decisions_independently.py) with the
re-implementation three_tests.py, and the companion three-state game for rho = 1/2, 1, 2."""
import os
import sys
import time
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from three_tests import Game, tests


def three_state(mid_low, mid_high):
    P = {'G': F(1, 4), 'B': F(1, 2), 'C': F(1, 4)}
    def gain(i, S, t):
        if t == 'G':
            return 1
        if t == 'C':
            return -1
        return mid_high if S else mid_low
    return Game(2, ['G', 'B', 'C'], P, gain)


def main():
    t0 = time.time()
    rows = []
    g = three_state(-1, 1)
    intended = {('G', 0): F(1, 4), ('B', 3): F(1, 2), ('C', 0): F(1, 4)}
    reveal = {('G', 3): F(1, 4), ('B', 0): F(1, 2), ('C', 0): F(1, 4)}
    rows.append(('critical all B (rho=1)', g, intended, (False, False, True), 'crit'))
    rows.append(('state revelation', g, reveal, (True, True, True), 'crit'))
    g0 = three_state(0, 0)
    rows.append(('zero B gain', g0, intended, (False, True, True), 'zero'))
    P2 = {'L': F(1, 4), 'R': F(1, 4), 'B': F(1, 2)}
    def seq(i, S, t):
        if t == 'B':
            return 1 if S else -3
        return 1 if (i == 0 and t == 'L') or (i == 1 and t == 'R') or S else -1
    g2 = Game(2, ['L', 'R', 'B'], P2, seq)
    rows.append(('distinct seed states: all adopt', g2, {(t, 3): p for t, p in P2.items()},
                 (False, False, True), 'seq'))
    g3 = Game(2, ['B'], {'B': F(1)}, lambda i, S, t: bin(S).count('1'))
    rows.append(('no dominant seed: all adopt', g3, {('B', 3): F(1)}, (False, False, False), 'nos'))
    rows.append(('no dominant seed: all low', g3, {('B', 0): F(1)}, (True, True, True), 'nos'))
    # check_decisions_independently.py fixtures (states 0,1; player(i,low,high) gains)
    def mk(pay, prior):
        def gain(i, S, t):
            return pay[t][i][1] if S else pay[t][i][0]
        return Game(2, list(range(len(prior))), dict(enumerate(prior)), gain)
    half = (F(1, 2), F(1, 2))
    ge = mk([((1, 1), (-1, -1)), ((-1, -1), (-1, 1))], half)
    rows.append(('exact, no common dominance', ge, {(0, 1): F(1, 2), (1, 3): F(1, 4), (1, 0): F(1, 4)},
                 (True, True, True), 'ie'))
    gb = mk([((1, 1), (-1, -1)), ((-1, -1), (-1, -1))], half)
    rows.append(('bounded only, no common dominance', gb, {(0, 1): F(1, 2), (1, 1): F(1, 2)},
                 (False, True, True), 'ib'))
    gu = mk([((2, 2), (-1, 2)), ((-2, 1), (-2, 1))], (F(1, 5), F(4, 5)))
    rows.append(('unrestricted only, no common dominance', gu, {(0, 3): F(1, 5), (1, 3): F(4, 5)},
                 (False, False, True), 'iu'))
    gz = mk([((0, 0), (0, 0))], (F(1),))
    rows.append(('unseedable zero game', gz, {(0, 3): F(1)}, (False, False, False), 'iz'))
    # companion game, rho = 1/2, 1, 2
    for rho in (F(1, 2), F(1), F(2)):
        exp = (False, False, rho >= 1)
        rows.append(('companion target, rho=%s' % rho, three_state(-1, rho), intended, exp, 'r%s' % rho))
    bad = 0
    for name, game, law, exp, key in rows:
        got = tests(game, law, key)
        flag = 'agrees' if got == exp else 'DIFFERS'
        bad += got != exp
        print('%-42s E=%s B=%s L=%s   expected %s %s' % (
            name, *['yes' if x else 'no' for x in got], '/'.join('yes' if x else 'no' for x in exp), flag))
    print('fixtures differing:', bad, ' time %.1fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
