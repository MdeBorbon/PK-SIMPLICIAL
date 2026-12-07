"""Exact incidence structure and PK-weight analysis for rank-3 arrangements.

Normals are rows of polynomials (sympy Poly in x over QQ) representing elements of
Q[x]/(m(x)); a 3x3 determinant vanishes iff its reduction mod m is the zero poly.
"""
import itertools
from fractions import Fraction

import sympy as sp

x = sp.Symbol("x")


def det3(a, b, c, m):
    d = (a[0] * (b[1] * c[2] - b[2] * c[1])
         - a[1] * (b[0] * c[2] - b[2] * c[0])
         + a[2] * (b[0] * c[1] - b[1] * c[0]))
    if m is not None:
        d = d.rem(m)
    return d


def is_zero(p):
    return p.is_zero


def points(normals, m):
    """All intersection points, as sorted tuples of line indices (0-based)."""
    n = len(normals)
    seen = {}
    for i, j in itertools.combinations(range(n), 2):
        if (i, j) in seen:
            continue
        pt = [i, j] + [k for k in range(n) if k not in (i, j)
                       and is_zero(det3(normals[i], normals[j], normals[k], m))]
        pt = tuple(sorted(pt))
        for a, b in itertools.combinations(pt, 2):
            seen[(a, b)] = pt
    return sorted(set(seen.values()))


def check_simple(normals, m):
    """Pairwise non-proportional: all 2x2 minors of each pair not all zero."""
    n = len(normals)
    for i, j in itertools.combinations(range(n), 2):
        a, b = normals[i], normals[j]
        minors = [a[0] * b[1] - a[1] * b[0], a[0] * b[2] - a[2] * b[0], a[1] * b[2] - a[2] * b[1]]
        if m is not None:
            minors = [p.rem(m) for p in minors]
        if all(p.is_zero for p in minors):
            return False
    return True


def B_matrix(n, pts):
    """B from Definition 3.6 (d=3): B_ii = sigma_i - 1, B_ij = 1 iff H_i cap H_j is a double point."""
    B = [[0] * n for _ in range(n)]
    for p in pts:
        if len(p) >= 3:
            for i in p:
                B[i][i] += 1
        else:
            i, j = p
            B[i][j] = B[j][i] = 1
    for i in range(n):
        B[i][i] -= 1
    return B


def pk_system(n, pts):
    """Return (particular solution p, kernel basis V) of B w = 1, sum w = 3, or None."""
    B = B_matrix(n, pts)
    A = sp.Matrix(B + [[1] * n])
    b = sp.Matrix([1] * n + [3])
    try:
        sol, params = A.gauss_jordan_solve(b)
    except ValueError:
        return None
    # sol is p + sum params * v
    tau = list(params)
    p = sol.subs({t: 0 for t in tau})
    V = []
    for t in tau:
        v = sol.diff(t)
        V.append(v)
    return [sp.Rational(c) for c in p], [[sp.Rational(c) for c in v] for v in V]


def constraints(n, pts):
    """Linear forms g(w) > 0 defining U (Definition 12.1), as (coeff list, const)."""
    cons = []
    for i in range(n):
        e = [0] * n
        e[i] = 1
        cons.append((e, 0))                       # w_i > 0
        cons.append(([-c for c in e], 1))         # 1 - w_i > 0
    for p in pts:
        if len(p) >= 3:
            e = [0] * n
            for i in p:
                e[i] = -1
            cons.append((e, 2))                   # 2 - sum_{i in p} w_i > 0
    return cons


def param_constraints(p, V, cons):
    """Express constraints in parameters t: a.t + c > 0."""
    out = []
    for e, c0 in cons:
        const = c0 + sum(ei * pi for ei, pi in zip(e, p))
        coeffs = [sum(ei * vi for ei, vi in zip(e, v)) for v in V]
        out.append((coeffs, sp.Rational(const)))
    return out


def max_slack(pc, k):
    """max eps s.t. a.t + c >= eps for all constraints (exact LP). Returns (eps, t)."""
    from sympy.solvers.simplex import lpmax
    ts = sp.symbols("t0:%d" % k) if k else ()
    eps = sp.Symbol("eps")
    cons = []
    for a, c in pc:
        expr = sum(ai * ti for ai, ti in zip(a, ts)) + c
        cons.append(expr >= eps)
    cons.append(eps <= 1)
    # free variables: lpmax assumes nonnegativity unless told otherwise -> shift
    # Use substitution t = u - v with u,v >= 0, eps = e1 - e2.
    us = sp.symbols("u0:%d" % k) if k else ()
    vs = sp.symbols("v0:%d" % k) if k else ()
    e1, e2 = sp.symbols("e1 e2")
    sub = {ti: ui - vi for ti, ui, vi in zip(ts, us, vs)}
    sub[eps] = e1 - e2
    cons2 = [cc.subs(sub) for cc in cons]
    nonneg = [s >= 0 for s in list(us) + list(vs) + [e1, e2]]
    val, argmax = lpmax(e1 - e2, cons2 + nonneg)
    tsol = [argmax[ui] - argmax[vi] for ui, vi in zip(us, vs)]
    return val, tsol


def vertices(pc, k):
    """Vertices of the closed polytope {a.t + c >= 0} in R^k (k <= 3), exact."""
    if k == 0:
        return [()]
    verts = set()
    for sub in itertools.combinations(range(len(pc)), k):
        M = sp.Matrix([pc[i][0] for i in sub])
        if M.det() == 0:
            continue
        rhs = sp.Matrix([-pc[i][1] for i in sub])
        t = M.LUsolve(rhs)
        if all(sum(a * ti for a, ti in zip(pc[j][0], t)) + pc[j][1] >= 0 for j in range(len(pc))):
            verts.add(tuple(t))
    return sorted(verts)
