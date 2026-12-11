"""Exact rational linear programming (two-phase simplex, Bland's rule).

Written for the finite-messages check; no floating point anywhere.
Variables are nonnegative.  Constraints are given as (coef_dict, sense, rhs)
with sense in {'=', '<=', '>='}; coef_dict maps variable names to numbers.
"""
from fractions import Fraction as F


class Infeasible(Exception):
    pass


class Unbounded(Exception):
    pass


RHS = -1  # key of the right-hand side in a sparse row


def _pivot(T, basis, r, col):
    """Sparse rows: dict column -> Fraction (nonzero only); RHS key holds the rhs."""
    pr = T[r]
    piv = pr[col]
    if piv != 1:
        pr = {k: v / piv for k, v in pr.items()}
        T[r] = pr
    for i, row in enumerate(T):
        if i == r:
            continue
        f = row.get(col)
        if not f:
            continue
        for k, v in pr.items():
            nv = row.get(k, 0) - f * v
            if nv:
                row[k] = nv
            else:
                row.pop(k, None)
    basis[r] = col


def _run(T, basis, ncols_allowed):
    """Maximize (Bland's rule); last row of T holds reduced costs d_j and -value."""
    m = len(T) - 1
    while True:
        d = T[m]
        cands = [j for j, v in d.items() if j != RHS and j < ncols_allowed and v > 0]
        if not cands:
            return
        col = min(cands)
        best = None
        for i in range(m):
            a = T[i].get(col)
            if a is not None and a > 0:
                key = (T[i].get(RHS, F(0)) / a, basis[i])
                if best is None or key < best[0]:
                    best = (key, i)
        if best is None:
            raise Unbounded()
        _pivot(T, basis, best[1], col)


def simplex(A, b, c):
    """max c.x s.t. A x = b, x >= 0.  Returns (value, x).  Raises Infeasible / Unbounded."""
    m = len(A)
    n = len(c)
    if m == 0:
        if any(cj > 0 for cj in c):
            raise Unbounded()
        return F(0), [F(0)] * n
    T = []
    for i in range(m):
        rhs = F(b[i])
        sgn = -1 if rhs < 0 else 1
        row = {j: sgn * F(v) for j, v in enumerate(A[i]) if v}
        row[n + i] = F(1)
        if rhs:
            row[RHS] = sgn * rhs
        T.append(row)
    basis = [n + i for i in range(m)]
    obj = {}
    for i in range(m):
        for k, v in T[i].items():
            if k == RHS or k < n:
                obj[k] = obj.get(k, 0) + v
    obj = {k: v for k, v in obj.items() if v}
    T.append(obj)
    _run(T, basis, n)  # artificials never re-enter
    if T[m].get(RHS, 0) != 0:  # minus the phase-1 value (sum of artificials)
        raise Infeasible()
    i = 0
    while i < len(T) - 1:
        if basis[i] >= n:
            j = min((j for j in T[i] if j != RHS and j < n), default=None)
            if j is None:
                T.pop(i)
                basis.pop(i)
                continue
            _pivot(T, basis, i, j)
        i += 1
    T = [{k: v for k, v in row.items() if k == RHS or k < n} for row in T]
    m2 = len(T) - 1
    cF = [F(v) for v in c]
    d = {j: v for j, v in enumerate(cF) if v}
    for i in range(m2):
        cb = cF[basis[i]]
        if cb:
            for k, v in T[i].items():
                nv = d.get(k, 0) - cb * v
                if nv:
                    d[k] = nv
                else:
                    d.pop(k, None)
    T[m2] = d
    _run(T, basis, n)
    x = [F(0)] * n
    for i in range(m2):
        x[basis[i]] = T[i].get(RHS, F(0))
    val = sum((cj * xj for cj, xj in zip(cF, x)), F(0))
    return val, x


class Model:
    """Named-variable LP builder."""

    def __init__(self):
        self.names = []
        self.idx = {}
        self.rows = []

    def var(self, name):
        if name not in self.idx:
            self.idx[name] = len(self.names)
            self.names.append(name)
        return name

    def add(self, coefs, sense, rhs):
        for k in coefs:
            self.var(k)
        self.rows.append((dict(coefs), sense, F(rhs)))

    def _presolve(self):
        """Fix variables that appear alone in an equality row; substitute them out."""
        rows = [({k: F(v) for k, v in c.items() if v}, s, F(r)) for c, s, r in self.rows]
        fixed = {}
        while True:
            hit = None
            for c, s, r in rows:
                if s == '=' and len(c) == 1:
                    (k, v), = c.items()
                    hit = (k, r / v)
                    break
            if hit is None:
                break
            k, val = hit
            if val < 0:
                raise Infeasible()
            fixed[k] = val
            new = []
            for c, s, r in rows:
                if k in c:
                    r = r - c[k] * val
                    c = {kk: vv for kk, vv in c.items() if kk != k}
                new.append((c, s, r))
            rows = new
        out = []
        for c, s, r in rows:
            if not c:
                ok = (r == 0) if s == '=' else (r >= 0 if s == '<=' else r <= 0)
                if not ok:
                    raise Infeasible()
                continue
            out.append((c, s, r))
        return fixed, out

    def _standard(self, extra_eq=()):
        fixed, prows = self._presolve()
        self._fixed = fixed
        names = [nm for nm in self.names if nm not in fixed]
        idx = {nm: j for j, nm in enumerate(names)}
        eqs = []
        nslack = 0
        for coefs, sense, rhs in prows + list(extra_eq):
            coefs = dict(coefs)
            if sense != '=':
                s = ('_slack', nslack)
                nslack += 1
                idx[s] = len(names)
                names.append(s)
                coefs[s] = 1 if sense == '<=' else -1
            eqs.append((coefs, rhs))
        A = []
        b = []
        for coefs, rhs in eqs:
            row = [F(0)] * len(names)
            for k, v in coefs.items():
                row[idx[k]] += F(v)
            A.append(row)
            b.append(rhs)
        return names, idx, A, b

    def maximize(self, obj):
        names, idx, A, b = self._standard()
        c = [F(0)] * len(names)
        const = F(0)
        for k, v in obj.items():
            if k in self._fixed:
                const += F(v) * self._fixed[k]
            else:
                c[idx[k]] += F(v)
        val, x = simplex(A, b, c)
        sol = {nm: self._fixed.get(nm, x[idx[nm]] if nm in idx else F(0)) for nm in self.names}
        return val + const, sol

    def feasible_point(self):
        return self.maximize({})

    def max_support(self, targets):
        """Return (point, support) where support is the set of target variables that can be
        positive in the feasible polytope and point is a feasible point positive on all of
        them.  Raises Infeasible.  Uses one homogenised LP:
            A x = lam b, lam >= 1, x_j >= t_j, t_j <= 1, maximise sum t_j.
        If the polytope is unbounded in a target direction this still returns the support."""
        names, idx, A, b = self._standard()
        n = len(names)
        fixed = self._fixed
        all_targets = list(targets)
        targets = [t for t in all_targets if t not in fixed]
        tpos = {t: i for i, t in enumerate(targets)}
        k = len(targets)
        # columns: x (n), lam, u (lam-1), t (k), s (x-t), w (1-t)
        N = n + 2 + 3 * k
        LAM, U = n, n + 1
        rows = []
        rhs = []
        for row, bi in zip(A, b):
            r = row + [-bi] + [F(0)] * (N - n - 1)
            rows.append(r)
            rhs.append(F(0))
        r = [F(0)] * N
        r[LAM] = F(1)
        r[U] = F(-1)
        rows.append(r)
        rhs.append(F(1))
        for t, j in tpos.items():
            xi = idx[t]
            r = [F(0)] * N
            r[xi] = F(1)
            r[n + 2 + j] = F(-1)
            r[n + 2 + k + j] = F(-1)
            rows.append(r)
            rhs.append(F(0))
            r = [F(0)] * N
            r[n + 2 + j] = F(1)
            r[n + 2 + 2 * k + j] = F(1)
            rows.append(r)
            rhs.append(F(1))
        c = [F(0)] * N
        for j in range(k):
            c[n + 2 + j] = F(1)
        val, x = simplex(rows, rhs, c)
        lam = x[LAM]
        support = {t for t, j in tpos.items() if x[n + 2 + j] > 0}
        assert all(x[n + 2 + tpos[t]] == 1 for t in support)
        point = {nm: (fixed[nm] if nm in fixed else x[idx[nm]] / lam) for nm in self.names}
        support |= {t for t in all_targets if t in fixed and fixed[t] > 0}
        assert {t for t in all_targets if point[t] > 0} == support
        return point, support
