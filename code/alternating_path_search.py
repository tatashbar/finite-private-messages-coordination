"""Targeted search with many labels for two-player cases, restricted to alternating activation
orders (p0, p1, p0, p1, ... or p1, p0, ...), each player having k active labels and one pooled
low label.  Exact LPs as in small_case_search.table_lp.

For each K (labels per player, including the low label):
  exact : max t > 0 with outcome = target  -> explicit scheme, smallest equilibrium re-computed
  error : min total-variation distance to the target over schemes of that configuration whose
          ordered gains are >= tau (a fixed small positive number), i.e. genuine strict schemes;
          the smallest equilibrium of the minimiser is re-computed directly.
usage: python3 -I alternating_path_search.py CASEFILE CASE_NUMBER KMAX  (CASEFILE from random_comparison)
"""
import ast
import os
import re
import sys
import time
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exact_lp import Model, Infeasible
from three_tests import Game
from equilibrium import smallest_equilibrium
from small_case_search import table_lp, atoms_from

TAU = F(1, 10 ** 6)


def parse_case(path, num):
    for line in open(path):
        if line.startswith('case %d ' % num):
            m = re.search(r"game (\{.*\}) target (\{.*?\}) \|", line)
            desc = ast.literal_eval(m.group(1))
            prior = {}
            for k, v in desc['prior'].items():
                prior[k] = F(v)
            base = {}
            for k, v in desc['gain d_i(low),d_i(high)'].items():
                i, t = k.split(',')
                t = int(t) if t.isdigit() else t
                base[int(i), t] = v
            states = list(prior)
            states = [int(s) if isinstance(s, str) and s.isdigit() else s for s in states]
            prior = {(int(k) if isinstance(k, str) and k.isdigit() else k): v for k, v in prior.items()}
            g = Game(2, states, prior, lambda i, S, t: base[i, t][1 if S else 0])
            law = {}
            for item in re.findall(r"\(([^,]+),(\d\d)\):([0-9/]+)", m.group(2)):
                t = int(item[0]) if item[0].isdigit() else item[0]
                bitsr = item[1]
                A = int(bitsr[0]) + 2 * int(bitsr[1])
                law[(t, A)] = F(item[2])
            return g, law
    raise KeyError(num)


def alt_order(k, first):
    order = []
    for r in range(k):
        order += [(first, r), (1 - first, r)]
    return tuple(order)


def min_error(game, K, cfg, law):
    k0, k1, order = cfg
    labs = [list(range(k0)) + ['lo'], list(range(k1)) + ['lo']]
    rank = {typ: r for r, typ in enumerate(order)}
    M = Model()
    P = lambda t, a, b: ('p', t, a, b)
    for t in game.states:
        M.add({P(t, a, b): 1 for a in labs[0] for b in labs[1]}, '=', game.prior[t])
    obj = {}
    for t in game.states:
        for A in range(4):
            coefs = {P(t, a, b): 1 for a in labs[0] for b in labs[1]
                     if ((a != 'lo') | 2 * (b != 'lo')) == A}
            # |nu' - nu| <= e_{t,A}
            c1 = dict(coefs); c1[('e', t, A)] = -1
            M.add(c1, '<=', law.get((t, A), 0))
            c2 = dict(coefs); c2[('e', t, A)] = 1
            M.add(c2, '>=', law.get((t, A), 0))
            obj[('e', t, A)] = F(-1, 2)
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
                M.add(coefs, '>=', TAU)
    try:
        val, x = M.maximize(obj)
    except Infeasible:
        return None
    atoms = atoms_from(x)
    got, _ = smallest_equilibrium(2, game.gain, atoms)
    tv = sum(abs(got.get(p, 0) - law.get(p, 0)) for p in set(got) | set(law)) / 2
    return -val, tv


def main():
    path, num, kmax = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    g, law = parse_case(path, num)
    print('case', num, 'from', os.path.basename(path), 'target', law)
    for K in range(2, kmax + 1):
        t0 = time.time()
        k = K - 1
        best = None
        exact = False
        for first in (0, 1):
            cfg = (k, k, alt_order(k, first))
            x = table_lp(g, K, cfg, law, 'strict')
            if x is not None:
                got, _ = smallest_equilibrium(2, g.gain, atoms_from(x))
                exact = {p: v for p, v in got.items() if v} == {p: v for p, v in law.items() if v}
                assert exact
            r = min_error(g, K, cfg, law)
            if r is not None and (best is None or r[1] < best[1]):
                best = r
        print('K=%d labels/player: exact scheme found=%s ; min TV over strict (gain>=1e-6) alternating schemes: LP %s, recomputed %s  (%.1fs)'
              % (K, exact, None if best is None else '%.6g' % float(best[0]),
                 None if best is None else '%.6g' % float(best[1]), time.time() - t0), flush=True)
        if exact:
            break


if __name__ == '__main__':
    main()
