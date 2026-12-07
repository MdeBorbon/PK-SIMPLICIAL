"""Parse the CEL database file (cn_hyperarr/database.py) as DATA, without executing it.

Only the literal right-hand sides of lines
    db_normals_CEL[(a, b, c)] = <tuple expression>
    db_invariants_CEL[(a, b, c)] = <tuple literal>
    db_wiring_CEL[(a, b, c)] = <tuple literal>
are read.  Expressions are parsed with the `ast` module and evaluated by a
whitelisting walker (numbers, tuples, + - * / **, unary -, the generator names,
and calls QQ(<int>)).  Anything else raises an error.

Each coordinate becomes a polynomial in a single number-field generator with
rational coefficients, reduced modulo the generator's minimal polynomial, so
zero tests are exact.
"""
import ast
import pickle
import re
import sys

import sympy as sp

SRC, OUT = sys.argv[1], sys.argv[2]
text = open(SRC, encoding="utf-8").read()

x = sp.Symbol("x")
MINPOLY = {
    "tau": x**2 - x - 1,
    "sqrt2": x**2 - 2,
    "sqrt3": x**2 - 3,
    "sqrt5": x**2 - 5,
    "rho": x**3 - 3 * x - 25,
    "gamma": x**4 - 3 * x**3 + 3 * x**2 - 3 * x + 1,
}
for k in range(1, 19):
    MINPOLY[f"r{k}"] = sp.minimal_polynomial(2 * sp.cos(2 * sp.pi / k), x)
MINPOLY = {g: sp.Poly(p, x, domain="QQ") for g, p in MINPOLY.items()}


class Unsafe(Exception):
    pass


def ev(node, gen_used):
    """Evaluate a whitelisted expression node to a sympy expression."""
    if isinstance(node, ast.Expression):
        return ev(node.body, gen_used)
    if isinstance(node, ast.Tuple):
        return tuple(ev(e, gen_used) for e in node.elts)
    if isinstance(node, ast.Constant) and isinstance(node.value, int):
        return sp.Integer(node.value)
    if isinstance(node, ast.Name):
        if node.id in MINPOLY:
            gen_used.add(node.id)
            return sp.Symbol(node.id)
        raise Unsafe(node.id)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
        v = ev(node.operand, gen_used)
        return -v if isinstance(node.op, ast.USub) else v
    if isinstance(node, ast.BinOp):
        a, b = ev(node.left, gen_used), ev(node.right, gen_used)
        if isinstance(node.op, ast.Add):
            return a + b
        if isinstance(node.op, ast.Sub):
            return a - b
        if isinstance(node.op, ast.Mult):
            return a * b
        if isinstance(node.op, ast.Div):
            return a / b
        if isinstance(node.op, ast.Pow) and isinstance(b, sp.Integer):
            return a ** b
        raise Unsafe(ast.dump(node))
    if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
            and node.func.id == "QQ" and len(node.args) == 1 and not node.keywords
            and isinstance(node.args[0], ast.Constant) and isinstance(node.args[0].value, int)):
        return sp.Integer(node.args[0].value)
    raise Unsafe(ast.dump(node))


def literal(s):
    return ast.literal_eval(s)


pat = re.compile(r"^(db_normals_CEL|db_invariants_CEL|db_wiring_CEL)\[\((\d+), (\d+), (\d+)\)\] = (.*)$", re.M)
blocks = {"db_normals_CEL": {}, "db_invariants_CEL": {}, "db_wiring_CEL": {}}
for m in pat.finditer(text):
    key = (int(m.group(2)), int(m.group(3)), int(m.group(4)))
    blocks[m.group(1)][key] = m.group(5)

db = {}
for key, s in blocks["db_normals_CEL"].items():
    used = set()
    tup = ev(ast.parse(s, mode="eval"), used)
    assert len(used) <= 1, (key, used)
    g = next(iter(used)) if used else None
    vecs = []
    for v in tup:
        row = []
        for c in v:
            if g is None:
                row.append(sp.Poly(c, x, domain="QQ"))
            else:
                p = sp.Poly(sp.together(c).subs(sp.Symbol(g), x), x, domain="QQ")
                row.append(p.rem(MINPOLY[g]))
        vecs.append(row)
    db[key] = {
        "gen": g,
        "normals": vecs,
        "inv": literal(blocks["db_invariants_CEL"][key]),
        "wiring": literal(blocks["db_wiring_CEL"][key]),
    }

pickle.dump({"db": db, "minpoly": MINPOLY}, open(OUT, "wb"))
from collections import Counter
print("parsed", len(db), Counter(d["gen"] for d in db.values()))
