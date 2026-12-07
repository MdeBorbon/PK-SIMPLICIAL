# Verification scripts for the CMP revision of "Euclidean ∨-systems and real PK arrangements"

Plain Python 3 (sympy, networkx); no SageMath needed. All tests are exact:
number-field elements are polynomials reduced modulo the minimal polynomial,
linear algebra and LP are over Q. Run from this folder.

    pip install sympy networkx
    python3 load_db.py <path to cn_hyperarr/database.py> db.pkl   # parse CEL database (as data, no exec)
    python3 run_table1.py          # Table 1: PK weights of all 119 CEL arrangements -> table1.pkl
    python3 run_families.py        # S–V families: vee-conditions, matroid = Grünbaum arrangement, weights
    python3 surjectivity.py        # S–V families fill the PK polytopes (Prop. 12.5)
    python3 restrictions.py        # all rank-3 restrictions of E6, E7, E8 matched to CEL arrangements (Table 2)
    python3 h_restrictions.py      # H3 = A(15,1), (H4,A1) = A(31,1)
    python3 galois_check.py        # Galois conjugates of H3, (H4,A1) = coordinate-transposed originals
    python3 rigidity.py            # join/meet propagation from a frame (Lemma 12.4, direct check)
    python3 realspace.py 15,1 0,1,2,10    # realisation space of A(15,1): lam^2 + lam - 1 = 0
    python3 realspace.py 31,1 0,1,3,13    # realisation space of A(31,1): 4 lam^2 - 6 lam + 1 = 0
    python3 a51.py                 # Silva's 51-line arrangement: system (12.1) has no solution
    python3 panov53.py             # Remark 12.7: 46 of the 95 sporadic arrangements violate [Panov09, Prop 5.3]
    python3 hessian_check.py       # Hessian identity used in the proof of Prop. 10.2

The database file is `cn_hyperarr/database.py` from https://github.com/sophiasage/cn_hyperarr
(or the PyPI sdist cn_hyperarr-0.0.1).

## Results obtained (December 2026)

* Table 1 reproduced exactly from the algebraic normals (independently of the wiring diagrams
  used in the SageMath notebook): 17 arrangements admit PK weights; dimensions/vertex counts
  A(6,1) 3/4, A(7,1) 2/3, A(8,1) 2/3, A(9,1) 3/5, A(10,2) 1/2, A(11,1) 1/2, A(13,1) 1/2,
  A(13,2) 1/2, and points for A(10,3), A(13,3), A(15,1), A(16,3), A(17,2), A(17,4), A(19,1),
  A(19,3), A(31,1). All t-vectors agree with the database invariants.
* Table 2 verified row by row by explicit matroid isomorphism (networkx), including
  A(17,2) ↔ (E8, A1²×A3), A(17,4) ↔ (E8, A2×A3), A(19,1) ↔ (E8, A2²×A1), A(19,3) ↔ (E8, A1³×A2).
  See restrictions_output.txt for all rank-3 restrictions of E6, E7, E8.
* All eight S–V families satisfy the vee-conditions identically in the parameters, and their
  weight maps are bijections onto the open PK polytopes (Table 3 of the revised paper).
* Strong projective rigidity by propagation for the 15 arrangements other than A(15,1), A(31,1).
  A(15,1) and A(31,1) each have exactly two labelled realisations (Galois conjugate), related by
  a relabelling of the lines.
* Silva's 51-line arrangement (arXiv:2610.28874): invariants reproduced; no PK weights.
