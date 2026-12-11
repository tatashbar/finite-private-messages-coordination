"""The example of Section 8 (last paragraph): exact targets of bit length O(B) that need
Omega(2^B) labels.  Game: states G, B, C with prior 1/4, 1/2, 1/4; gain +1 in G, -1 in C, and in
B -1 against low and +1 against high.  Target: both high on all of B, both low on C, both high
on mass s = 2^-B of G and both low on the rest of G.

For each B we build an explicit path scheme (two alternating tracks), compute its smallest
equilibrium directly and exactly, and compare the label count with the bound of the text:
middle-state high mass < (4K-7)s, i.e. K > (1/(2s)+7)/4.
Optional: brute-force minimum number of labels for small B (small_case_search.py).
usage: python3 -I exponential_example.py BMAX [BRUTE_BMAX]
"""
import os
import sys
import time
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from equilibrium import smallest_equilibrium, ordered_gains
from three_tests import Game, test_E, test_B, test_L
from small_case_search import brute_E


def game():
    P = {'G': F(1, 4), 'B': F(1, 2), 'C': F(1, 4)}
    def gain(i, S, t):
        if t == 'G':
            return 1
        if t == 'C':
            return -1
        return 1 if S else -1
    return Game(2, ['G', 'B', 'C'], P, gain)


def target(s):
    return {('G', 3): s, ('G', 0): F(1, 4) - s, ('B', 3): F(1, 2), ('C', 0): F(1, 4)}


def bits(law):
    return sum(v.numerator.bit_length() + v.denominator.bit_length() for v in law.values())


def path_scheme(s):
    # smallest H with sup of path mass s(2H-1) > 1/2
    H = 1
    while s * (2 * H - 1) <= F(1, 2):
        H += 1
    j = 1
    while True:
        x = F(1, 2 ** j)
        b = [s * (1 - x)]
        if H >= 2:
            b.append((s + b[0]) * (1 - x))
        while len(b) < H:
            b.append(b[-1] * (1 - x))
        tot = sum(b)
        if tot >= F(1, 2):
            break
        j += 1
    c = F(1, 2) / tot
    b = [v * c for v in b]
    atoms = [('G', (0, 1), s / 2), ('G', (1, 0), s / 2),
             ('G', ('lo', 'lo'), F(1, 4) - s), ('C', ('lo', 'lo'), F(1, 4))]
    for k, v in enumerate(b):
        atoms.append(('B', (k, k + 1), v / 2))
        atoms.append(('B', (k + 1, k), v / 2))
    atoms = [a for a in atoms if a[2] > 0]
    return H, atoms, b


def main():
    bmax = int(sys.argv[1])
    brute_max = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    g = game()
    print('B  s        target_bits  path_labels_per_player(K)  lower_bound_K>(1/(2s)+7)/4  law_exact  strict_order  time')
    for B in range(2, bmax + 1):
        t0 = time.time()
        s = F(1, 2 ** B)
        H, atoms, b = path_scheme(s)
        law, active = smallest_equilibrium(2, g.gain, atoms)
        law = {p: v for p, v in law.items() if v}
        tgt = {p: v for p, v in target(s).items() if v}
        order = []
        for k in range(H + 1):
            order += [(0, k), (1, k)]
        og = ordered_gains(2, g.gain, atoms, order)
        strict = all(og[t] > 0 for t in order)
        K = H + 2  # labels 0..H and one low label
        lb = (F(1, 2) / s + 7) / 4
        print('%-2d %-8s %-12d %-26d %-27s %-10s %-13s %.1fs' % (
            B, s, bits(tgt), K, '%s (K>=%d)' % (lb, int(lb) + 1), law == tgt, strict, time.time() - t0))
    for B in range(2, brute_max + 1):
        s = F(1, 2 ** B)
        t0 = time.time()
        res = [test_E(g, target(s)) is not None]
        mk = None
        for K in range(1, 6):
            if brute_E(g, target(s), K) is not None:
                mk = K
                break
        print('B=%d: E test %s; brute-force minimum labels per player (search up to 5): %s  (%.1fs)'
              % (B, 'yes' if res[0] else 'no', mk, time.time() - t0))


if __name__ == '__main__':
    main()
