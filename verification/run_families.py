import pickle
import sys

import sympy as sp

sys.path.insert(0, ".")
import arr
import families as F

T1 = pickle.load(open("table1.pkl", "rb"))
by_gr = {v["grunbaum"]: (k, v) for k, v in T1.items()}

out = {}
for name, fam in F.FAMILIES.items():
    gr = fam["grunbaum"]
    key, ent = by_gr[gr]
    n = len(fam["u"])
    pts = F.matroid_points(fam["u"])
    iso = F.iso_lines(n, pts, ent["pts"])
    ok, nus = F.vee_check(fam, pts)
    r = F.weights(fam)
    tot = sp.simplify(sum(r))
    # weights in CEL labelling
    wcel = [None] * n
    for i, j in iso.items():
        wcel[j] = r[i]
    # check PK linear system B w = 1 identically
    B = arr.B_matrix(n, ent["pts"])
    lin_ok = all(sp.simplify(sum(B[i][j] * wcel[j] for j in range(n)) - 1) == 0 for i in range(n))
    # PK polytope vertices as w-vectors
    p, V = ent["p"], ent["V"]
    verts_w = [[p[i] + sum(tk * V[k][i] for k, tk in enumerate(tv)) for i in range(n)] for tv in ent["verts"]]
    print("=" * 70)
    print(name, "-> Grunbaum A%s" % (gr,), "CEL key", key, "| isomorphic:", iso is not None,
          "| vee-conditions:", ok, "| sum r =", tot, "| B r = 1:", lin_ok)
    print("  weights:", r)
    print("  PK polytope vertices (CEL labelling):")
    for vw in verts_w:
        print("   ", vw)
    out[name] = dict(iso=iso, r=r, wcel=wcel, verts=verts_w, pts=pts, cel_pts=ent["pts"], nus=nus)

pickle.dump(out, open("families.pkl", "wb"))
