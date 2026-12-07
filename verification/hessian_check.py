"""Exact symbolic check of the gradient/Hessian of
    phi(t) = log det R(t) - sum_i w_i t_i,   R(t) = sum_i e^{t_i} u_i u_i^T,
and of the identity
    xi^T Hess(t) xi = 1/2 sum_{i,j} (v_i . v_j)^2 (xi_i - xi_j)^2,
    v_i = e^{t_i/2} R(t)^{-1/2} u_i  (so (v_i.v_j)^2 = e^{t_i+t_j} (u_i^T R^{-1} u_j)^2).
We use s_i = e^{t_i} as symbols; d/dt_j = s_j d/ds_j.
"""
import itertools
import sympy as sp


def check(d, n, U):
    s = sp.symbols("s0:%d" % n, positive=True)
    w = sp.symbols("w0:%d" % n)
    xi = sp.symbols("xi0:%d" % n)
    u = [sp.Matrix(col) for col in U]
    R = sp.zeros(d, d)
    for i in range(n):
        R += s[i] * u[i] * u[i].T
    logdet = sp.log(R.det())
    # gradient of phi in t-coordinates
    grad = [sp.simplify(s[j] * sp.diff(logdet, s[j]) - w[j]) for j in range(n)]
    Rinv = R.inv()
    grad_formula = [s[j] * (u[j].T * Rinv * u[j])[0, 0] - w[j] for j in range(n)]
    for j in range(n):
        assert sp.simplify(grad[j] - grad_formula[j]) == 0
    # Hessian in t-coordinates
    H = sp.zeros(n, n)
    for i in range(n):
        for j in range(n):
            H[i, j] = s[j] * sp.diff(grad[i], s[j])
    G = sp.zeros(n, n)  # G_ij = e^{t_i+t_j} (u_i^T R^{-1} u_j)^2 = (v_i.v_j)^2
    for i in range(n):
        for j in range(n):
            G[i, j] = s[i] * s[j] * ((u[i].T * Rinv * u[j])[0, 0]) ** 2
    Hformula = sp.diag(*[s[i] * (u[i].T * Rinv * u[i])[0, 0] for i in range(n)]) - G
    assert sp.simplify(H - Hformula) == sp.zeros(n, n)
    # Parseval: sum_j (v_i.v_j)^2 = |v_i|^2
    for i in range(n):
        assert sp.simplify(sum(G[i, j] for j in range(n)) - s[i] * (u[i].T * Rinv * u[i])[0, 0]) == 0
    # sum-of-squares identity
    xv = sp.Matrix(xi)
    lhs = (xv.T * H * xv)[0, 0]
    rhs = sp.Rational(1, 2) * sum(G[i, j] * (xi[i] - xi[j]) ** 2 for i in range(n) for j in range(n))
    assert sp.simplify(lhs - rhs) == 0
    return True


# d=2, n=3 generic-looking vectors; d=3, n=4 (one with a reducible configuration too)
print(check(2, 3, [[1, 0], [1, 2], [3, -1]]))
print(check(3, 4, [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 2, 3]]))
# reducible example: e1, e2, e3 and e1+e2 -> components {1,2,4} and {3}
print(check(3, 4, [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0]]))


def kernel_dim_numeric(U, svals):
    """Rank of the Hessian at given s (exact rationals) -> kernel = constants on components."""
    d = len(U[0]); n = len(U)
    u = [sp.Matrix(col) for col in U]
    R = sp.zeros(d, d)
    for i in range(n):
        R += svals[i] * u[i] * u[i].T
    Rinv = R.inv()
    G = sp.Matrix(n, n, lambda i, j: svals[i] * svals[j] * ((u[i].T * Rinv * u[j])[0, 0]) ** 2)
    H = sp.diag(*[sum(G[i, j] for j in range(n)) for i in range(n)]) - G
    return n - H.rank()


s_vals = [sp.Rational(1), sp.Rational(2), sp.Rational(3), sp.Rational(5)]
print("kernel dim, irreducible (e1,e2,e3,e1+e2+... ) :",
      kernel_dim_numeric([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 2, 3]], s_vals))
print("kernel dim, reducible (e1,e2,e3,e1+e2):",
      kernel_dim_numeric([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0]], s_vals))
