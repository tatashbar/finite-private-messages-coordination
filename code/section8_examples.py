"""Exact checks of the worked examples of Section 8 that have no program in the package.

1. L/R/B example: explicit path scheme with b_0 = lam/6, b_1 = lam(1/2+b_0)/3, b_k = lam b_{k-1}/3;
   smallest equilibrium computed directly; strict ordered gains; B mass on the path.
2. Zero middle-gain example: brute force E_K (K <= 3) and B_K (K = 2).
3. Critical example: brute force E_3 and B_3.
"""
import os
import sys
import time
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from equilibrium import smallest_equilibrium, ordered_gains
from three_tests import Game
from small_case_search import brute_E, brute_B


def lrb():
    P = {'L': F(1, 4), 'R': F(1, 4), 'B': F(1, 2)}
    def seq(i, S, t):
        if t == 'B':
            return 1 if S else -3
        return 1 if (i == 0 and t == 'L') or (i == 1 and t == 'R') or S else -1
    return Game(2, ['L', 'R', 'B'], P, seq)


def three(mid_low, mid_high):
    P = {'G': F(1, 4), 'B': F(1, 2), 'C': F(1, 4)}
    def gain(i, S, t):
        return 1 if t == 'G' else (-1 if t == 'C' else (mid_high if S else mid_low))
    return Game(2, ['G', 'B', 'C'], P, gain)


def main():
    g = lrb()
    print('1. L/R/B path scheme (labels 0..H per player, one pooled low tuple for remaining B mass)')
    print('   lam        H   B-mass-on-path        TV-to-all-high   law=intended  strict-order')
    for lam, H in [(F(9, 10), 6), (F(99, 100), 10), (F(999, 1000), 14), (F(9999, 10000), 18)]:
        b = [lam / 6]
        b.append(lam * (F(1, 2) + b[0]) / 3)
        while len(b) < H:
            b.append(lam * b[-1] / 3)
        atoms = [('L', (0, 1), F(1, 4)), ('R', (1, 0), F(1, 4))]
        for k, v in enumerate(b):
            atoms += [('B', (k, k + 1), v / 2), ('B', (k + 1, k), v / 2)]
        spare = F(1, 2) - sum(b)
        assert spare > 0
        atoms.append(('B', ('lo', 'lo'), spare))
        law, act = smallest_equilibrium(2, g.gain, atoms)
        intended = {('L', 3): F(1, 4), ('R', 3): F(1, 4), ('B', 3): sum(b), ('B', 0): spare}
        order = []
        for k in range(H + 1):
            order += [(0, k), (1, k)]
        og = ordered_gains(2, g.gain, atoms, order)
        print('   %-10s %-3d %-21s %-16s %-13s %s' % (lam, H, '%.12f' % float(sum(b)), '%.3e' % float(spare),
              {p: v for p, v in law.items() if v} == intended, all(og[t] > 0 for t in order)))
    print('   (B mass on an infinite path at lam=1 equals 1/6 + (2/9)*(3/2) = %s)' % (F(1, 6) + F(2, 9) * F(3, 2)))
    t0 = time.time()
    tgt = {('G', 0): F(1, 4), ('B', 3): F(1, 2), ('C', 0): F(1, 4)}
    gz = three(0, 0)
    print('2. zero middle gain: brute E_1..3:', [brute_E(gz, tgt, K) is not None for K in (1, 2, 3)],
          ' brute B_1, B_2:', [brute_B(gz, tgt, K, ('z', K)) is not None for K in (1, 2)])
    gc = three(-1, 1)
    print('3. critical (gain -1/+1): brute E_1..3:', [brute_E(gc, tgt, K) is not None for K in (1, 2, 3)],
          ' brute B_1..3:', [brute_B(gc, tgt, K, ('c', K)) is not None for K in (1, 2, 3)])
    print('time %.1fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
