"""Recompute Table 1: which arrangements in the CEL database admit PK weights."""
import pickle
import sys
import time

import sympy as sp

sys.path.insert(0, ".")
import arr

D = pickle.load(open("db.pkl", "rb"))
db, MINPOLY = D["db"], D["minpoly"]

results = {}
t0 = time.time()
for key in sorted(db):
    d = db[key]
    m = MINPOLY[d["gen"]] if d["gen"] else None
    N = d["normals"]
    n = len(N)
    assert arr.check_simple(N, m), key
    pts = arr.points(N, m)
    # t-vector check against database invariants: t_k = number of points of multiplicity k
    from collections import Counter
    tv = Counter(len(p) for p in pts)
    tvec = tuple(tv.get(k, 0) for k in range(2, max(tv) + 1))
    gr = d["inv"][0]
    ok_t = tuple(d["inv"][2]) == tvec
    sysres = arr.pk_system(n, pts)
    entry = {"grunbaum": gr, "n": n, "pts": pts, "tvec": tvec, "tvec_ok": ok_t}
    if sysres is None:
        entry["status"] = "no solution"
    else:
        p, V = sysres
        k = len(V)
        cons = arr.constraints(n, pts)
        pc = arr.param_constraints(p, V, cons)
        eps, tstar = arr.max_slack(pc, k)
        entry.update({"p": p, "V": V, "dim": k, "eps": eps})
        if eps > 0:
            entry["status"] = "PK"
            entry["verts"] = arr.vertices(pc, k)
        else:
            entry["status"] = "solution, not PK"
    results[key] = entry
    print(key, gr, n, tvec, "t-ok" if ok_t else "T-MISMATCH", entry["status"],
          entry.get("dim", ""), "nverts=%d" % len(entry.get("verts", [])) if "verts" in entry else "",
          "%.1fs" % (time.time() - t0), flush=True)

pickle.dump(results, open("table1.pkl", "wb"))
pk = [(results[k]["grunbaum"], results[k]["dim"], len(results[k]["verts"])) for k in results if results[k]["status"] == "PK"]
print("PK arrangements:", len(pk))
for g in sorted(pk):
    print(g)
