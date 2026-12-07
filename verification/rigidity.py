"""Strong projective rigidity via join/meet propagation (purely combinatorial).

Fix a projective frame: 4 lines, no 3 concurrent. A point of the matroid is 'known' once
two known lines pass through it; a line is 'known' once it passes through two distinct
known points. If every line becomes known, then any realisation (over any field) is
determined by the frame, so the realisation space modulo PGL(3) has at most one point:
the matroid is strongly projectively rigid (and realisable over Q).
"""
import itertools
import pickle

T1 = pickle.load(open("table1.pkl", "rb"))


def propagate(n, pts, frame):
    known = set(frame)
    changed = True
    while changed:
        changed = False
        kp = [p for p in pts if len(known.intersection(p)) >= 2]
        for l in range(n):
            if l in known:
                continue
            through = [p for p in kp if l in p]
            if len(through) >= 2:
                known.add(l)
                changed = True
    return known


def general_position(pts, quad):
    for tri in itertools.combinations(quad, 3):
        for p in pts:
            if set(tri) <= set(p):
                return False
    return True


for key, ent in sorted(T1.items()):
    if ent["status"] != "PK":
        continue
    n, pts = ent["n"], ent["pts"]
    best = None
    for quad in itertools.combinations(range(n), 4):
        if not general_position(pts, quad):
            continue
        k = propagate(n, pts, quad)
        if best is None or len(k) > len(best[1]):
            best = (quad, k)
        if len(k) == n:
            break
    print("A%s: n=%d, propagation from frame %s reaches %d/%d lines -> %s" % (
        ent["grunbaum"], n, best[0], len(best[1]), n,
        "strongly rigid" if len(best[1]) == n else "not decided by propagation"))
