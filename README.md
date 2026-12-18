# K3 surfaces, Kummer surfaces and involutions of the Fermat quartic

Computer checks for the paper *Enriques and Kummer Surfaces Arising from K3 Involutions*
by Deep Bhattacharjee, Pallab Nandi and Catherine Demetriades (Preprints.org 202602.0098, revised version).

All computations are exact (SymPy rational and cyclotomic arithmetic, integer lattices).
Requirements: Python 3, SymPy 1.14, NetworkX 3 (for `disjoint_lines.py`).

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

Run, for example, `python3 code/disjoint_lines.py`. Outputs are in `logs/`.

## Main facts checked

* Aut(X₄, h) has order 1536 and 103 involutions in six classes (sizes 4, 24, 3, 24, 24, 24).
* NS(X₄) is spanned by the 48 lines, discriminant −64, T(X₄) = diag(8, 8), X₄ ≅ Km(E_i × E_2i).
* Symplectic quotients: Km(E_i × E_i), Km(E_2i × E_2i), Km(E_i × E_4i).
* At most 12 lines are pairwise disjoint; 156 even eights of lines.
* Torsion-r dyon orbits with attractor K3 = X₄: (σ₁(r) + Σ_{d|r} χ₋₄(d))/2 = 1, 2, 2, 4, 4, 6, 4, 8 for r = 1..8.

## Licence

See `LICENSE`.
