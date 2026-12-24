# Complete pure-ghost factor at target length 11; F4 fourth-transfer exploration

Continuation of 5b4632f2ff552fdf6e38311fcd9ec6468bf4f1cd. Main score remains 76. No new gate or induced positive map is claimed.

## SU3: complete pure-ghost factor in the native target charge

At dotted charge (3,2), the pure-ghost factor of the target length-11 sector has ghost length four and seven first scalar spectators of flavour bidegree (5,2). Its entire adjacent ghost complex has dimensions

| Ghost length | 3 | 4 | 5 |
|---|---:|---:|---:|
| Literal exterior monomials | 2208 | 4032 | 1568 |
| Outgoing classical rank | 1881 | 1568 | 0 |

All species of positive dotted degree at most three occur in these slots; at length three and total degree five no higher jet is possible. The divided-jet classical split is the bracket convolution of the two positive-degree jets, using one unordered species split and, for equal species, the exterior colour ordering. The differential is extended with the odd derivation sign. Thus the length-three inputs include all third-ghost and all two-second-ghost monomials. This is a subcomplex of literal finite-colour polynomials, not a selected parity or Cartan restriction.

Exact integer elimination yields the displayed ranks in the full torus-weight blocks. Two finite-prime replays agree blockwise, and an independent JavaScript implementation of the traceless defining matrices, enumeration, signs and rational elimination agrees on the dimensions, ranks and all 583 remaining ghost cohomology dimensions. All 2208 columns of the squared differential vanish. A second literal implementation of the convolution using ordered pairs and exterior bit-crossing signs verifies twice each of the 6240 columns of both maps. The independent Python and JavaScript runs use the same divided-jet bracket convention. No independent scientific reviewer has approved this PR.

The degree-four ghost cohomology is a full colour representation with dimension 4032-1881-1568=583, containing one singlet. Let the first-scalar polynomial factor be the complete bidegree-(5,2) space and let its scalar-bracket ideal be the full previously certified submodule. Its quotient has dimension 11882. The complete character multiplication of the ghost cohomology and that scalar quotient, with Weyl-denominator and signed permutation checks, yields invariant dimension 90.

The improved pure-ghost bound is valid in the full target complex. First tensor the entire pure-ghost boundary space with all seven scalar spectators. Then for each ghost cycle multiply by a scalar bracket and its remaining spectators: this is an actual boundary, because the degree-two matter primitive has classical image that bracket and the ghost factor is closed. The matter primitive and the ghost cycle have total length ten. Consequently the quotient of pure-ghost cycles by these actual boundaries has character bounded by the ghost cohomology tensored with the scalar quotient. Exactness of invariants in characteristic zero is used only to count dimensions; no averaging operator is constructed.

The three pure second-ghost sectors have combined invariant dimension 2004+2004+591=4599, and outgoing rank 1665. Their incoming boundaries now have rank at least 4599-1665-90=2844, replacing the earlier 2732. Add the previously established full 2227 leading matter-sector boundary directions and all marked-scalar leading directions from MIXED_AND_TRANSFER.md. Those primitives have spill into the earlier pure-ghost or matter sectors; independence follows by the same literal triangular leading-term argument, with the entire pure-ghost block now first. The two remaining marked-scalar residual upper bounds are still 110 and 80. In particular we have not required the pure-ghost block to be entirely spanned.

Thus the full classical incoming rank is at least

    16141 - 1665 - 90 - 110 - 80 = 14196,

and the complete classical H dimension at target length 11 is at most

    16141 - 14196 - 1665 = 280.

This improves 392 to 280. It does not decide the classical rank exactly or the first-page quotient, much less the induced d2 from source length 12. All other lengths and all first-correction freedom remain part of the problem.

Replay: python -B complete_ghost_su3.py. The calculation was performed in standalone Python (independent NumPy defining-matrix multiplication) and JavaScript implementations, then factored into the existing helper library for publication. The full first Python run printed 583, 1, 90. A second run completed the new ordered-bitmask comparison and both ghost ranks before the repeated scalar calculation reached a 120-second cap. No new scalar rank is inferred from that interrupted replay.

## F4: additional weight constraints tested, no new bound claimed

The full Weyl orbit of the four-root abelian ideal was used to enumerate all disjoint pairs. There are 12960 distinct eight-root union exterior words and 28 dominant weights among them. Each such word is in the image of the fourth dotted transfer, because the two exchanged exterior words have identical fourth-transfer signs and nonzero coefficient of magnitude 48. This is an explicit family of necessary equations, not a substitution for the native augmented matrix.

The additional weight (0,0,0,7) has four such independent words. Its dominating irreducible possibilities in the full exterior-eight character are (0,0,0,7), (0,0,1,6), (0,1,0,5), (1,1,0,4), (2,0,0,5). The respective multiplicities of this weight are 1,8,3,5,3 and the complete nine-scalar Schur multiplicities are 5,7,18,51,17. In particular the already necessary (0,0,1,6) component alone can account for these four words; the new weight does not strengthen the previous 58 fourth-transfer scalar-paired constraint lower bound. Simultaneous integer enumeration of the prior two weight constraints and the new one gives minimum 58. This exploration is retained as a failed improvement; no independent full character review of this new table was performed.

The F4 dual-domain bound 306112 and classical rank lower bound 352374 remain unchanged. Both compatibility rows and both homogeneous dual directions must still be retained. No augmented membership, positive third/fourth map, complete frontier, physical product, instanton or chaos conclusion is asserted. No projections or prohibited scans were used, and the sole ledger was left unchanged. Keep this checkpoint in draft pending independent review.
