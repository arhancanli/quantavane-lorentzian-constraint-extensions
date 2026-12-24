Program for "Self-adjoint extensions of the Lorentzian Hamiltonian constraint of loop quantum gravity"
(Arhan Canli, Quantavane), version 1.0. No proof depends on it.

Python 3.9 or newer. python3 -m pip install numpy scipy. Run it inside this folder; it takes about ten seconds.
./run_and_check.sh python3 check_conjugation.py fails unless the line RESULT ALL CHECKS PASSED is in the output and no check failed.

check_conjugation.py
   Floating point. One vertex with three edges with spins 1/2, 1/2, 1 and three fixed arcs. The program builds Q, the volume V,
   the Euclidean term H, K = i[V,H] and the Lorentzian term t from the formulas of Section 2, without real factors, on states with
   loops of total degree at most two. Checks: complex conjugation reverses J and respects the holonomies; complex conjugation
   changes H and t into the operators with the opposite numbering of the edges, which are those of the mirror graph; t is
   symmetric; H and t are not zero.
   Controls (they have to fail as symmetries): complex conjugation alone; complex conjugation times the parity of the arcs, which
   commutes with H and anticommutes with t; and the symmetry of t if its last factor is read with braces instead of a commutator.
