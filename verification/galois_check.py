"""Check that the Galois conjugate (sqrt5 -> -sqrt5, i.e. phi -> 1 - phi) of the H3 and
(H4,A1) arrangements equals the image of the original under a coordinate transposition,
so the two labelled realisations differ only by a relabelling."""
import sys
sys.path.insert(0, ".")
import sympy as sp
import h_restrictions as H   # builds L3, L31 over Q(phi) on import

x = H.x
def conj(p):
    return sp.Poly(p.as_expr().subs(x, 1 - x), x, domain="QQ").rem(H.m)

def same_set(A, B):
    return len(A) == len(B) and all(any(H.proportional(a, b) for b in B) for a in A)

for name, L, swap in (("H3", H.L3, (0, 2, 1)), ("(H4,A1)", H.L31, (0, 2, 1))):
    C = [[conj(c) for c in v] for v in L]
    S = [[v[i] for i in swap] for v in L]
    print(name, "conjugate == coordinate-transposed original (as sets of lines):", same_set(C, S),
          "| conjugate == original:", same_set(C, L))
