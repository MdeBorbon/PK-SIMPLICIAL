"""Schreiber--Veselov rank-3 families: exact checks.

Each covector is alpha = lambda * u with u a fixed rational direction and lambda^2 a
rational function of the parameters (data transcribed from [SV14, Appendix]).
We check:
  (1) the vee-conditions symbolically (in Gram form, no square roots needed);
  (2) the matroid of the directions is isomorphic to the claimed Grunbaum arrangement;
  (3) the squared Euclidean lengths r_i = lambda_i^2 u_i^T G^{-1} u_i (the weights);
  (4) whether the weight map fills the open PK polytope (done in run_families.py).
"""
import itertools
import pickle
import sys

import networkx as nx
import sympy as sp

sys.path.insert(0, ".")
import arr

R = sp.Rational
t, s, c1, c2, c3, g = sp.symbols("t s c1 c2 c3 gamma", positive=True)
gm = sp.Symbol("gamma")  # gamma may be negative

E1, E2, E3 = (1, 0, 0), (0, 1, 0), (0, 0, 1)

FAMILIES = {
    "A3(c1,c2,c3)": dict(
        params=(c1, c2, c3),
        u=[E1, E2, E3, (-1, 1, 0), (-1, 0, 1), (0, -1, 1)],
        lam2=[c1, c2, c3, c1 * c2, c1 * c3, c2 * c3],
        grunbaum=(6, 1)),
    "D3(t,s)": dict(
        params=(t, s),
        u=[(1, 1, 1), (1, -1, -1), (1, -1, 1), (1, 1, -1), E2, E3, E1],
        lam2=[1, 1, 1, 1, 2 * (s - t + 1) / t, 2 * (t - s + 1) / s, 2 * (s + t - 1)],
        grunbaum=(7, 1)),
    "B3(c1,c2,c3,gamma)": dict(
        params=(c1, c2, c3, gm),
        u=[E1, E2, E3, (0, 1, 1), (1, 0, 1), (1, 1, 0), (0, -1, 1), (-1, 0, 1), (-1, 1, 0)],
        lam2=[2 * c1 * (c1 + gm), 2 * c2 * (c2 + gm), 2 * c3 * (c3 + gm),
              c2 * c3, c1 * c3, c1 * c2, c2 * c3, c1 * c3, c1 * c2],
        grunbaum=(9, 1)),
    "B3(c1,c2,c3,-c3)": dict(
        params=(c1, c2, c3),
        u=[E1, E2, (0, 1, 1), (1, 0, 1), (1, 1, 0), (0, -1, 1), (-1, 0, 1), (-1, 1, 0)],
        lam2=[2 * c1 * (c1 - c3), 2 * c2 * (c2 - c3),
              c2 * c3, c1 * c3, c1 * c2, c2 * c3, c1 * c3, c1 * c2],
        grunbaum=(8, 1)),
    "(AB4(t),A1)_2": dict(
        params=(t,),
        u=[E1, E2, E3, (1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1), (1, 1, 1)],
        lam2=[2, 2, 2, 1, 1 / (4 * t**2 + 1), 1, 1 / (4 * t**2 + 1), 1, 1 / (4 * t**2 + 1),
              2 * t**2 / (t**2 + 1)],
        grunbaum=(10, 2)),
    "(AB4(t),A1)_1": dict(
        params=(t,),
        u=[E1, E2, E3, (1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1),
           (1, 2, 1), (1, -2, 1), (1, 2, -1), (1, -2, -1)],
        lam2=[2 * (2 * t**2 + 1), 8 * (t**2 + 1), 2 * t**2 * (2 * t**2 - 1) / (t**2 + 1), 2, 2,
              2 * t**2, 2 * t**2, t**2, t**2, t**2, t**2],
        grunbaum=(11, 1)),
    "G3(t)": dict(
        params=(t,),
        u=[E1, E2, (1, 1, 0), (1, -1, 0), (2, 1, 0), (1, 2, 0), E3,
           (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1), (1, 1, 1), (1, 1, -1)],
        lam2=[2 * t + 1, 2 * t + 1, 2 * t + 1, (2 * t - 1) / 3, (2 * t - 1) / 3, (2 * t - 1) / 3, 3 / t,
              1, 1, 1, 1, 1, 1],
        grunbaum=(13, 1)),
    "F3(t)": dict(
        params=(t,),
        u=[E1, E2, E3, (1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1),
           (1, 1, 1), (1, -1, 1), (1, 1, -1), (1, -1, -1)],
        lam2=[4 * t**2 + 2] * 3 + [1] * 6 + [2 * t**2] * 4,
        grunbaum=(13, 2)),
}


def rat_poly(v):
    return [sp.Poly(sp.Integer(c), arr.x, domain="QQ") for c in v]


def matroid_points(U):
    N = [rat_poly(u) for u in U]
    assert arr.check_simple(N, None)
    return arr.points(N, None)


def incidence_graph(n, pts):
    G = nx.Graph()
    for i in range(n):
        G.add_node(("L", i), kind="L")
    for k, p in enumerate(pts):
        G.add_node(("P", k), kind="P")
        for i in p:
            G.add_edge(("L", i), ("P", k))
    return G


def iso_lines(n, ptsA, ptsB):
    """Return a bijection of line indices A->B realising a matroid isomorphism, or None."""
    GA, GB = incidence_graph(n, ptsA), incidence_graph(n, ptsB)
    gm_ = nx.algorithms.isomorphism.GraphMatcher(
        GA, GB, node_match=lambda a, b: a["kind"] == b["kind"])
    for m in gm_.isomorphisms_iter():
        return {a[1]: b[1] for a, b in m.items() if a[0] == "L"}
    return None


def gram(fam):
    U = [sp.Matrix(u) for u in fam["u"]]
    L2 = [sp.sympify(l) for l in fam["lam2"]]
    G = sp.zeros(3, 3)
    for u, l in zip(U, L2):
        G += l * u * u.T
    return U, L2, sp.simplify(G)


def vee_check(fam, pts):
    U, L2, G = gram(fam)
    Gi = sp.simplify(G.inv())
    ok = True
    nus = {}
    for p in pts:
        if len(p) == 2:
            i, j = p
            val = sp.simplify((U[i].T * Gi * U[j])[0, 0])
            ok &= (val == 0)
        else:
            M = sp.zeros(3, 3)
            for i in p:
                M += L2[i] * U[i] * U[i].T
            nu = sp.simplify((M * Gi).trace() / 2)
            D = sp.simplify(M * Gi * M - nu * M)
            ok &= (D == sp.zeros(3, 3))
            nus[p] = nu
    return ok, nus


def weights(fam):
    U, L2, G = gram(fam)
    Gi = G.inv()
    return [sp.factor(sp.simplify(l * (u.T * Gi * u)[0, 0])) for u, l in zip(U, L2)]
