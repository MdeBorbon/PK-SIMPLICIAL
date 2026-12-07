"""H3 mirror arrangement and the restriction (H4, A1), over Q(phi), phi^2 = phi + 1.
Elements are sympy Polys in x reduced mod x^2 - x - 1. Match with CEL A(15,1), A(31,1)."""
import itertools
import pickle
import sys

import sympy as sp

sys.path.insert(0, ".")
import arr
import families as F

x = arr.x
m = sp.Poly(x**2 - x - 1, x, domain="QQ")
H = sp.Rational(1, 2)


def P(expr):
    return sp.Poly(sp.sympify(expr), x, domain="QQ").rem(m)


PHI = P(x)
PHIINV = P(x - 1)  # 1/phi = phi - 1
ONE = P(1)
ZERO = P(0)


def even_perms(n):
    for p in itertools.permutations(range(n)):
        inv = sum(1 for i in range(n) for j in range(i + 1, n) if p[i] > p[j])
        if inv % 2 == 0:
            yield p


def h3_roots():
    roots = []
    for i in range(3):
        for sgn in (1, -1):
            v = [ZERO] * 3; v[i] = P(sgn); roots.append(v)
    base = [P(H), P(H * x), P(H * (x - 1))]
    for p in even_perms(3):
        for signs in itertools.product((1, -1), repeat=3):
            v = [None] * 3
            for k in range(3):
                v[p[k]] = (base[k] * signs[k]).rem(m)
            roots.append(v)
    return roots


def h4_roots():
    roots = []
    for i in range(4):
        for sgn in (1, -1):
            v = [ZERO] * 4; v[i] = P(sgn); roots.append(v)
    for signs in itertools.product((1, -1), repeat=4):
        roots.append([P(H * s_) for s_ in signs])
    base = [ZERO, P(H), P(H * x), P(H * (x - 1))]
    for p in even_perms(4):
        for signs in itertools.product((1, -1), repeat=3):
            v = [None] * 4
            v[p[0]] = ZERO
            for k in range(1, 4):
                v[p[k]] = (base[k] * signs[k - 1]).rem(m)
            roots.append(v)
    return roots


def proportional(a, b):
    for i, j in itertools.combinations(range(len(a)), 2):
        if not (a[i] * b[j] - a[j] * b[i]).rem(m).is_zero:
            return False
    return True


def distinct_lines(vecs):
    out = []
    for v in vecs:
        if all(c.is_zero for c in v):
            continue
        if not any(proportional(v, w) for w in out):
            out.append(v)
    return out


def norm2(v):
    return sum((c * c) for c in v).rem(m)


T1 = pickle.load(open("table1.pkl", "rb"))
by_gr = {v["grunbaum"]: v for v in T1.values()}

r3 = h3_roots()
assert len(r3) == 30
assert all(norm2(v) == ONE for v in r3), "H3 roots must be unit vectors"
L3 = distinct_lines(r3)
pts3 = arr.points(L3, m)
print("H3: lines", len(L3), "iso to A(15,1):", F.iso_lines(len(L3), pts3, by_gr[(15, 1)]["pts"]) is not None)

r4 = h4_roots()
assert len(r4) == 120, len(r4)
assert all(norm2(v) == ONE for v in r4)
# restrict to W = e1^perp: covector alpha|_W has coordinates (a2, a3, a4)
restr = [v[1:] for v in r4]
L31 = distinct_lines(restr)
pts31 = arr.points(L31, m)
print("(H4,A1): lines", len(L31), "iso to A(31,1):", F.iso_lines(len(L31), pts31, by_gr[(31, 1)]["pts"]) is not None)
