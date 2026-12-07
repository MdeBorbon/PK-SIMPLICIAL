"""Realisation space (modulo PGL(3)) of a rank-3 matroid given by its points (maximal sets
of concurrent lines), computed by join/meet propagation from a fixed frame, introducing
a parameter when propagation stalls (lines through a known point: L1 + lam*L2).
Lines/points are kept as primitive polynomial vectors over QQ[params].
Output: the polynomial equations on the parameters from all incidences."""
import itertools
import pickle
import sys

import sympy as sp


def prim(v, gens):
    polys = [sp.Poly(c, *gens, domain="QQ") for c in v]
    nz = [p for p in polys if not p.is_zero]
    if not nz:
        return None
    gcd = nz[0]
    for p in nz[1:]:
        gcd = gcd.gcd(p)
    polys = [p.exquo(gcd) if not p.is_zero else p for p in polys]
    return [p.as_expr() for p in polys]


def cross(a, b):
    return [sp.expand(a[1] * b[2] - a[2] * b[1]), sp.expand(a[2] * b[0] - a[0] * b[2]),
            sp.expand(a[0] * b[1] - a[1] * b[0])]


def det3(a, b, c):
    return sp.expand(sum(ai * ci for ai, ci in zip(cross(a, b), c)))


def realisation_space(n, pts, frame, verbose=True):
    params = []
    L = {}
    fr = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]]
    for i, v in zip(frame, fr):
        L[i] = [sp.Integer(c) for c in v]
    def point_coords(p):
        kl = [i for i in p if i in L]
        if len(kl) < 2:
            return None
        return prim(cross(L[kl[0]], L[kl[1]]), params or [sp.Symbol("_dummy")])
    while len(L) < n:
        progress = False
        for l in range(n):
            if l in L:
                continue
            kp = [p for p in pts if l in p and len([i for i in p if i in L]) >= 2]
            if len(kp) >= 2:
                P1, P2 = point_coords(kp[0]), point_coords(kp[1])
                v = prim(cross(P1, P2), params or [sp.Symbol("_dummy")])
                if v is None:
                    raise RuntimeError("degenerate join")
                L[l] = v
                progress = True
        if progress:
            continue
        # introduce a parameter: a line through one known point
        cand = None
        for l in range(n):
            if l in L:
                continue
            kp = [p for p in pts if l in p and len([i for i in p if i in L]) >= 2]
            if len(kp) == 1:
                cand = (l, kp[0]); break
        if cand is None:
            raise RuntimeError("needs a free line (2 parameters) - not implemented")
        l, p = cand
        kl = [i for i in p if i in L]
        lam = sp.Symbol("lam%d" % len(params))
        params.append(lam)
        L[l] = [sp.expand(a + lam * b) for a, b in zip(L[kl[0]], L[kl[1]])]
        if verbose:
            print("  parameter", lam, "for line", l, "through point", p)
    # incidence equations
    eqs = set()
    for p in pts:
        if len(p) >= 3:
            for a, b, c in itertools.combinations(p, 3):
                d = det3(L[a], L[b], L[c])
                if d != 0:
                    eqs.add(sp.factor(d))
    return params, L, sorted(eqs, key=str)


if __name__ == "__main__":
    T1 = pickle.load(open("table1.pkl", "rb"))
    target = tuple(int(a) for a in sys.argv[1].split(","))
    ent = next(v for v in T1.values() if v["grunbaum"] == target)
    n, pts = ent["n"], ent["pts"]
    frame = tuple(int(a) for a in sys.argv[2].split(","))
    params, L, eqs = realisation_space(n, pts, frame)
    print("A%s: %d parameters, %d distinct incidence equations" % (target, len(params), len(eqs)))
    # factor and collect irreducible factors common to all equations
    if params:
        G = sp.groebner([sp.numer(sp.together(e)) for e in eqs], *params, order="lex")
        print("Groebner basis:")
        for gpoly in G.exprs:
            print("   ", sp.factor(gpoly))
    pickle.dump((params, L, eqs, pts), open("realspace_%d_%d.pkl" % target, "wb"))
