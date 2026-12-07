"""The 51-line sporadic simplicial arrangement of Silva (arXiv:2610.28874), built from its
definition A51 = I.[1:0:0] u I.[0:phi:1] u I.[0:1:s] over K = Q(s), s^4 - s^2 - 1 = 0,
phi = s^2.  Check the stated invariants and test for PK weights (Lemma 12.2)."""
import itertools
import sys
from collections import Counter

import sympy as sp

sys.path.insert(0, ".")
import arr

x = arr.x
m = sp.Poly(x**4 - x**2 - 1, x, domain="QQ")


def P(e):
    return sp.Poly(sp.sympify(e), x, domain="QQ").rem(m)


PHI = P(x**2)
PHIINV = P(x**2 - 1)
half = sp.Rational(1, 2)


def mat(rows):
    return [[P(c) for c in r] for r in rows]


def mul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(3)), P(0)).rem(m) for j in range(3)] for i in range(3)]


def key(M):
    return tuple(tuple(tuple(c.all_coeffs()) for c in r) for r in M)


kappa = mat([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
eta = mat([[1, 0, 0], [0, -1, 0], [0, 0, -1]])
rho = [[P(half), P(-half * x**2), P(half * (x**2 - 1))],
       [P(half * x**2), P(half * (x**2 - 1)), P(-half)],
       [P(half * (x**2 - 1)), P(half), P(half * x**2)]]

I3 = mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
group = {key(I3): I3}
frontier = [I3]
while frontier:
    new = []
    for A in frontier:
        for g in (kappa, eta, rho):
            Bm = mul(A, g)
            k = key(Bm)
            if k not in group:
                group[k] = Bm
                new.append(Bm)
    frontier = new
print("group order", len(group))

seeds = [[P(1), P(0), P(0)], [P(0), PHI, P(1)], [P(0), P(1), P(x)]]


def act(M, v):
    return [sum((M[i][k] * v[k] for k in range(3)), P(0)).rem(m) for i in range(3)]


def proportional(a, b):
    for i, j in itertools.combinations(range(3), 2):
        if not (a[i] * b[j] - a[j] * b[i]).rem(m).is_zero:
            return False
    return True


lines = []
orbit_of = []
for oi, sd in enumerate(seeds):
    for M in group.values():
        v = act(M, sd)
        if not any(proportional(v, w) for w in lines):
            lines.append(v)
            orbit_of.append(oi)
print("lines", len(lines), Counter(orbit_of))
pts = arr.points(lines, m)
tv = Counter(len(p) for p in pts)
print("t-vector", dict(sorted(tv.items())))
n = len(lines)
res = arr.pk_system(n, pts)
if res is None:
    print("PK linear system B w = 1, sum w = 3: NO SOLUTION -> A51 admits no PK weights")
else:
    p, V = res
    print("PK linear system solvable; kernel dim", len(V))
    cons = arr.constraints(n, pts)
    pc = arr.param_constraints(p, V, cons)
    eps, _ = arr.max_slack(pc, len(V))
    print("max slack", eps, "-> PK" if eps > 0 else "-> not PK")
