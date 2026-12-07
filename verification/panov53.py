"""Remark 12.4: count sporadic arrangements violating [Panov09, Prop. 5.3]:
for every line L_j, the lines meeting L_j in double points must be concurrent."""
import pickle
T1 = pickle.load(open("table1.pkl", "rb"))
def is_family(gr):
    n, k = gr
    return k == 1 and (n % 2 == 0 or n % 4 == 1)
viol, total, viol_pk = 0, 0, []
for key, e in sorted(T1.items()):
    if is_family(e["grunbaum"]):
        continue
    total += 1
    n, pts = e["n"], e["pts"]
    big = [set(p) for p in pts]
    bad = False
    for j in range(n):
        D = {k for p in pts if len(p) == 2 and j in p for k in p if k != j}
        if len(D) >= 3 and not any(D <= p for p in big):
            bad = True; break
    viol += bad
    if not bad and e["status"] == "PK":
        viol_pk.append(e["grunbaum"])
print("sporadic arrangements:", total, "| violating Prop 5.3 property:", viol)
print("sporadic PK arrangements (all satisfy the property):", sorted(viol_pk))
