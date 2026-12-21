# K3 surfaces, Kummer surfaces and involutions of the Fermat quartic

Computer checks for the paper *Enriques and Kummer Surfaces Arising from K3 Involutions*
by Deep Bhattacharjee and Pallab Nandi (Preprints.org 202602.0098, version 2).

## Authors

* **Deep Bhattacharjee** (corresponding author), ORCID [0000-0003-0466-750X](https://orcid.org/0000-0003-0466-750X).
  Formerly, Electro-Gravitational Space Propulsion Laboratory (EGSPL), Bhubaneswar, India;
  formerly, University of Calcutta (Heramba Chandra College), Kolkata, India.
* **Pallab Nandi**, Scientist-B, Solid State Physics Laboratory (SSPL),
  Defence Research and Development Organisation (DRDO), Delhi, India;
  formerly, Indian Institute of Science Education and Research (IISER) Kolkata, India.

All computations are exact (SymPy rational and cyclotomic arithmetic, integer lattices).
Requirements: Python 3, SymPy 1.14, NetworkX 3 (for `disjoint_lines.py`), mpmath 1.3 and PARI/GP 2.15 (for `attractor_heights.py`).

| script | what it checks | paper |
|---|---|---|
| `code/involutions.py` | the 1536 projective automorphisms of the Fermat quartic, its 103 involutions, the six conjugacy classes, eigenspaces, fixed loci and the symplectic test det/λ | Theorem A, classification table |
| `code/common.py` | the 48 lines and their intersection matrix (each line meets 14 others) | Lemma on the lines, NS lattice |
| `code/discriminant_subgroup.py` | a Z-basis of NS (determinant −64), the action of each symplectic class on NS, and the subgroup H of the discriminant group | Theorem C |
| `code/quotient_curves.py` | the lattice spanned by curves on each quotient Y (consistency check: −16, −64, −256·16²) | Computations appendix |
| `code/fibrations.py` | j-invariants and invariants I, J of the elliptic fibrations on the quotients | isotrivial fibration, remark |
| `code/horikawa_smooth.py` | smoothness of the branch curve in the Horikawa example | Horikawa example |
| `code/disjoint_lines.py` | sets of pairwise disjoint lines: maximum 12 (128 sets, none with sum in 2·NS); 64,332 sets of 8, of which 156 are even eights | Theorem E |
| `code/attractor_orbits.py` | orbits of the orientation-preserving isometries of diag(8,8), diag(4,4), diag(4,16), diag(16,16) on their index-r sublattices, r ≤ 8 (dyon charge orbits whose attractor K3 is X₄ or one of its Kummer quotients) | Theorem F |
| `code/singular_k3_counts.py` | exact counts of singular K3 surfaces with d ≤ N (one reduced form per class) for N = 10³, …, 10⁷, split into Kummer surfaces, surfaces with no Enriques quotient and surfaces that cover an Enriques surface | Theorem G, Table 3 |
| `code/attractor_heights.py` | the attractor height S₁ = −log((2 Im τ)¹² \|η(τ)\|⁴⁸): the exact mean formula for 13 discriminants against L′(1, χ)/L(1, χ) from PARI/GP (30 digits), the closed forms at e^{2πi/3}, i, 2i, and the minimum over d ≤ 20000 | Theorem H, Theorems 11.6, 11.9 |
| `code/height_checks.py` | the volume π/18 of the counting region, the attractor identity (symbolic), the integral of Proposition 11.11 and the constants of Theorem 11.12 and Corollary 11.13 | Proposition 10.3, Theorem 11.12 |

Run, for example, `python3 code/disjoint_lines.py`. Outputs are in `logs/`.

## Main facts checked

* Aut(X₄, h) has order 1536 and 103 involutions in six classes (sizes 4, 24, 3, 24, 24, 24).
* NS(X₄) is spanned by the 48 lines, discriminant −64, T(X₄) = diag(8, 8), X₄ ≅ Km(E_i × E_2i).
* Symplectic quotients: Km(E_i × E_i), Km(E_2i × E_2i), Km(E_i × E_4i).
* At most 12 lines are pairwise disjoint; 156 even eights of lines.
* Torsion-r dyon orbits with attractor K3 = X₄: (σ₁(r) + Σ_{d|r} χ₋₄(d))/2 = 1, 2, 2, 4, 4, 6, 4, 8 for r = 1..8.
* Singular K3 surfaces with d ≤ 10⁷: 5,516,718,037; Kummer 12.494 %, covering an Enriques surface 87.494 % (limits 1/8 and 7/8, main term π N^{3/2}/18).
* Attractor height: S₁ > 4 for every singular K3 surface, minimum 4.0844… at d = 3; S₁(X₄) = 4.3385…; mean over d ≤ N equal to 6 log N − 24.6057… + o(1), and 12 log 2 lower over Kummer surfaces.

## Licence

See `LICENSE`.
