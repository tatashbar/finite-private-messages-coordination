"""Smallest Bayes-Nash equilibrium of an explicit finite joint signal law, computed directly.

A scheme is a list of atoms (theta, labels, mass), labels a tuple with one label per player.
Start with every type low; activate a type (player, label) whenever its probability-weighted
gain against the currently active opponent types is strictly positive; stop when no inactive
type has positive gain.  By monotonicity of gains every activation is forced, so the result
is the smallest equilibrium; the final inactive types have nonpositive gain.
"""
from fractions import Fraction as F


def smallest_equilibrium(n, gain, atoms):
    atoms = [(t, tuple(lab), F(m)) for t, lab, m in atoms if m]
    by_type = {}
    for k, (t, lab, m) in enumerate(atoms):
        for i in range(n):
            by_type.setdefault((i, lab[i]), []).append(k)
    mask = [0] * len(atoms)
    g = {}
    for typ, ks in by_type.items():
        i = typ[0]
        g[typ] = sum((atoms[k][2] * F(gain(i, 0, atoms[k][0])) for k in ks), F(0))
    active = set()
    cand = [typ for typ, v in g.items() if v > 0]
    while cand:
        typ = cand.pop()
        if typ in active or not g[typ] > 0:
            continue
        active.add(typ)
        i = typ[0]
        for k in by_type[typ]:
            t, lab, m = atoms[k]
            old = mask[k]
            new = old | 1 << i
            mask[k] = new
            for j in range(n):
                if j == i:
                    continue
                o = (j, lab[j])
                if o in active:
                    continue
                Sold = old & ~(1 << j)
                Snew = new & ~(1 << j)
                g[o] += m * (F(gain(j, Snew, t)) - F(gain(j, Sold, t)))
                if g[o] > 0:
                    cand.append(o)
    law = {}
    for (t, lab, m), A in zip(atoms, mask):
        law[t, A] = law.get((t, A), F(0)) + m
    # final check: every inactive type has nonpositive gain against final actions
    for typ, ks in by_type.items():
        if typ in active:
            continue
        i = typ[0]
        tot = sum((atoms[k][2] * F(gain(i, mask[k] & ~(1 << i), atoms[k][0])) for k in ks), F(0))
        assert tot <= 0
    return law, active


def ordered_gains(n, gain, atoms, order):
    """Gain of each type in `order` (list of (player,label)) against opponents earlier in order."""
    rank = {typ: r for r, typ in enumerate(order)}
    out = {}
    for t, lab, m in atoms:
        for i in range(n):
            typ = (i, lab[i])
            if typ not in rank:
                continue
            S = 0
            for j in range(n):
                if j != i and (j, lab[j]) in rank and rank[(j, lab[j])] < rank[typ]:
                    S |= 1 << j
            out[typ] = out.get(typ, F(0)) + F(m) * F(gain(i, S, t))
    return out
