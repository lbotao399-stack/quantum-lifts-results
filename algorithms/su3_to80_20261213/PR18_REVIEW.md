# Independent review of PR18 at 1a38a0eeb38870d38415a79ce0645cbd1330f1de

All 21 changed public files were read: the six scope/proof documents, both independent-review scripts, all native-boundary and transfer scripts, the character helper, and the C++ character implementation. The new work in this directory does not alter those files or the score ledger.

## Findings

1. **The middle-terminal 521 bound is not the unresolved best result.** The existing maximal-length theorem and `su3-maximal-length.json` already give exactly 19 permanent classes, with incoming rank `6118−19=6099`. The proposed new bound `6118−5597=521` is compatible with this result but cannot be presented as narrowing the best known unresolved interval. The independent literal invariance equations in `complete_columns.py` verify the exact dimension 19.

2. **The length-13 middle calculation does not decide the live length-12 to length-11 second differential.** That decision requires the entire length-11 middle space, including 158079 native cochains and all homogeneous first corrections. The full Taylor-intertwining proof in this directory now decides that column exactly, with second-page rank zero. It also decides the source-length-10 and source-length-11 columns.

3. **PR18's nonterminal target bound is only a classical bound.** The latest script `marked_scalar_su3.py` gives incoming classical rank at least 14309 and classical dimension at most `16141−14309−1665=167`. It does not provide a classical basis, a second-page quotient, or a positive lift. The triangular leading-term arguments retain spill into earlier complete literal sectors and are correctly stated as lower-rank bounds, not exact full ranks. The additional scalar minors count genuine directions modulo the previously used ideal; the substitution test is an equivariant independence proof, not a replacement native differential.

4. **The terminal target-zero result is sound and was independently replayed, but is also historical.** The Python bracket contraction gives rank 56, determinant 204929208725502799872, residues 980712 and 402297, and trace-metric determinant −3. The separate JavaScript exterior ideal gives 132 nonzero entries and rank 56 at both primes. These imply the complete terminal rank 1665 by the stated equivariant surjection. The older maximal-length theorem already gives the same zero cohomology.

5. **The F4 results remain necessary-constraint bounds.** The full scalar character, dotted-transfer witnesses and weight multiplicity arguments support the stated type of lower bound. The 17784 orbit-family rank is explicitly not the full transfer rank or an invariant scalar-paired rank and must not be added to the classical bound. The full `658488 by 5584247` augmented membership problem, including both compatibility rows and both homogeneous dual directions, is still absent from PR18. None of its character or orbit computations decides fourth-page survival.

6. **One advertised independent artifact was absent from the reviewed changed-file set; the gap is now closed.** `COMPLETE_GHOST_FACTOR.md` reports an independent JavaScript replay of the entire 2208→4032→1568 pure-ghost complex and its 583-dimensional intermediate cohomology. PR18's only JavaScript file was `review_su3.js`, which checks the 56-by-64 terminal bracket ideal. The new standalone `full_ghost_independent.js` in this directory now reproduces all complete rational weight-block ranks in a different integral colour basis, all 6240 squared-differential columns, and all 7808 conjugation commutation columns. See [the complete replay receipt](FULL_GHOST_REPLAY.md). The original producer is unchanged.

7. **Several summaries are stale.** The PR body reports target dimension bound 392 while later scripts establish 167, and the middle 521 narrative omits the older exact value 19. Updating the narrative must distinguish recovered historical evidence, new complete zero-map decisions, and still-incomplete native ranks. No scientific gate follows from any of these partial bounds alone.

## Checks executed in this review

- The unchanged Python terminal bracket calculation: exit 0.
- The unchanged JavaScript terminal exterior-ideal calculation: exit 0.
- `complete_columns.py`: exit 0; exact terminal dimensions 40, 19, 0; independent rational invariance ranks 200, 93, 0; five exhaustive possible image types; independent tableaux and Jacobi--Trudi exclusions; complete zero second-page ranks for source lengths 10, 11, and 12.
- `ward_five.py`: exit 0; 2048 native colour assignments, 12288 exact output equations, and no residual, using unchanged pinned operators.

The full F4 augmented matrix, the large scalar witness evaluations, and the complete first seven-slot Ward replay were not rerun. Their historical receipts and source were read at the specified commit. No projection construction, new prohibited-rank scan, private input, score edit or positive-differential claim occurred.

## Remaining decisive calculation

For this specific three-charge chain, only source lengths 7, 8 and 9 remain for the second differential. Their target lengths are 6, 7 and 8. The present full-module argument would require second-order Ward identities through ten, nine and eight active slots, respectively. The existing first-order extension through twelve is relevant, but the corresponding higher-slot second-order identities have not been established by this review. One can instead solve the complete native source, correction and target equations at those lengths; reducing only a terminal or marked subfactor is insufficient. Both routes must retain all finite-colour relations and all homogeneous correction freedom.
