"""Bijectivity of the weight maps of the multi-parameter S--V families onto the open PK
polytopes, via explicit inverse maps; one-parameter families via monotonicity/limits."""
import sympy as sp

c1, c2, c3, t, s = sp.symbols("c1 c2 c3 t s", positive=True)
g = sp.Symbol("gamma")

# --- A3(c1,c2,c3), c_i > 0, on A(6,1): p0 = 1/C, p_i = c_i/C, weight of pair {i,j} = p_i + p_j
C = 1 + c1 + c2 + c3
a, b, c = sp.symbols("a b c")  # weights of the three lines through 'vertex 0': (1+c_i)/C
fwd = {a: (1 + c1) / C, b: (1 + c2) / C, c: (1 + c3) / C}
# inverse: p0 = (a+b+c-1)/2, p_i = (weight_i - p0); c_i = p_i/p0
p0 = (a + b + c - 1) / 2
inv = {c1: (a - p0) / p0, c2: (b - p0) / p0, c3: (c - p0) / p0}
chk = [sp.simplify(fwd[v].subs(inv) - v) for v in (a, b, c)]
print("A3 inverse ok:", chk == [0, 0, 0],
      "| c_i>0 <=> a-b-c+1>0 etc., and p0>0 <=> a+b+c>1 (PK tetrahedron)")

# --- D3(t,s), |s-t|<1, s+t>1, on A(7,1): barycentric (A,B,Cc) of the PK 2-simplex
A_, B_, C_ = sp.symbols("A B Cc", positive=True)
fwdD = {A_: (s + t - 1) / (s + t + 1), B_: (s - t + 1) / (s + t + 1)}
invD = {s: (A_ + B_) / (1 - A_), t: (1 - B_) / (1 - A_)}
print("D3 inverse ok:", [sp.simplify(fwdD[v].subs(invD) - v) for v in (A_, B_)] == [0, 0],
      "| third coordinate:", sp.simplify(((t - s + 1) / (s + t + 1)).subs(invD)))

# --- B3(c1,c2,c3,gamma), c_i>0, c_i+gamma>0, on A(9,1): short weights s_i = (c_i+gamma)/(C+gamma)
S1, S2, S3, Dd = sp.symbols("S1 S2 S3 D", positive=True)
Cb = c1 + c2 + c3
fwdB = [(ci + g) / (Cb + g) for ci in (c1, c2, c3)]
sig = S1 + S2 + S3
invB = {c1: Dd * (1 + S1 - S2 - S3) / 2, c2: Dd * (1 + S2 - S1 - S3) / 2,
        c3: Dd * (1 + S3 - S1 - S2) / 2, g: Dd * (sig - 1) / 2}
print("B3 inverse ok:", [sp.simplify(f.subs(invB) - Si) for f, Si in zip(fwdB, (S1, S2, S3))] == [0, 0, 0],
      "| c_i+gamma =", [sp.factor(sp.simplify((ci + g).subs(invB))) for ci in (c1, c2, c3)])

# --- B3(c1,c2,c3,-c3), c1,c2 > c3 > 0, on A(8,1): s_i = (c_i - c3)/(c1+c2), i=1,2
fwd8 = [(c1 - c3) / (c1 + c2), (c2 - c3) / (c1 + c2)]
inv8 = {c1: S1 + (1 - S1 - S2) / 2, c2: S2 + (1 - S1 - S2) / 2, c3: (1 - S1 - S2) / 2}  # normalised c1+c2=1
print("B3(-c3) inverse ok:", [sp.simplify(f.subs(inv8) - Si) for f, Si in zip(fwd8, (S1, S2))] == [0, 0])

# --- one-parameter families: the distinguished weight is strictly monotone with the right limits
for name, w, t0 in [("(AB4,A1)_2", t**2 / (2 * t**2 + 1), 0),
                    ("(AB4,A1)_1", (2 * t**2 - 1) / (3 * (2 * t**2 + 1)), 1 / sp.sqrt(2)),
                    ("G3", 1 / (2 * t + 1), sp.Rational(1, 2)),
                    ("F3", t**2 / (2 * t**2 + 1), 0)]:
    d = sp.factor(sp.diff(w, t))
    print(name, "dw/dt =", d, "| limits:", sp.limit(w, t, t0, "+"), sp.limit(w, t, sp.oo))
