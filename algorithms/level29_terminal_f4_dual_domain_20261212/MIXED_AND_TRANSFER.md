# Mixed-ghost native boundaries and three independent F4 transfer witnesses

Continuation of bc6e9b18d540dde2d3a30535443ed4828d78021e. The canonical score stays 76. No full positive differential, new family, or completed frontier is asserted.

## SU3: target length 11, same complete ordinary charge (3,2;5,2,0)

Keep the earlier triangular boundary construction in CONTINUATION.md, ordering ++, --, 12, +- before the differentiated-scalar sectors. In addition to the same-dot bracket and scalar bracket ideals, use the mixed first-ghost bracket. All statements below concern actual finite-colour polynomial coefficients in eight colours, including both conjugation parities.

For +1 and +2, add a mixed second ghost as the second marked letter in the length-10 primitive. Its classical split has the mixed first-ghost bracket as its leading term in the original differentiated-scalar sector. The split of the original differentiated scalar contributes only to the earlier +- sector. The complete new leading ghost ideal consists of both same-dot bracket ideals and the mixed bracket ideal at bidegree (2,2); its ambient dimension is 28 times 28. The scalar bracket ideal uses disjoint scalar spectator factors and still spills only into the earlier 12 sector. Their combined leading-term quotient is the tensor product of the two full polynomial-factor quotients, with the marked adjoint untouched. In particular no claim is made that the spill terms themselves vanish.

For the +- sector there are two first plus ghosts, one first minus ghost, one mixed second ghost, and seven scalars. In a length-10 primitive take one first plus ghost and two mixed second ghosts. The two second ghosts are odd, so their native exterior product produces the two signed mixed-bracket terms, with the second ghost left over as the mark. This entire classical differential lies in the +- sector. Include all such primitives, not merely products of distinct commuting Cartan colours. Add the same-dot leading ideal and the earlier scalar ideal as before. The combined ghost-and-mark ambient dimension is 28 times 8 times 8. The scalar ideal acts on separate factors. Both constructions preserve all earlier triangular boundaries; independent new leading terms give independent full boundaries.

Exact rational sparse elimination in every torus weight gives:

| Native ghost space | Ambient | Same-dot rank | Combined rank | Quotient | Nonempty input weight blocks |
|---|---:|---:|---:|---:|---:|
| First ghosts (2,2) | 784 | 384 | 636 | 148 | 37 |
| First ghosts (2,1), one mixed second-ghost mark | 1792 | 512 | 735 | 1057 | 37 |

Two independent dense modular replays use literal exterior bitmasks, matrix commutators and the signed Leibniz rule; both primes 1000003 and 1000033 reproduce both ranks. The producer uses rational elimination, then two modular rank checks in every block. The previous three complete scalar-ideal calculations also replay. Complete torus-weight characters, not just the tabulated total dimensions, enter the invariant pairing; the two Weyl denominator implementations agree.

| Second letter | Previous residual upper bound | New residual upper bound |
|---|---:|---:|
| ++ | 1665 | 1665 |
| +- | 272 | 202 |
| -- | 0 | 0 |
| +1 | 416 | 110 |
| -1 | 0 | 0 |
| +2 | 312 | 80 |
| -2 | 0 | 0 |
| 12 | 0 | 0 |

The full native length-11 space remains 16141-dimensional. Thus the incoming classical rank is at least 16141-1665-202-110-80 = 14084. Its outgoing rank is exactly 1665 by the previous terminal calculation. The length-11 classical cohomology therefore has dimension at most 392, improving the earlier bound of 1000 by 608. The remaining 392 is an upper bound, not a cohomology basis, not a second-page dimension and not a lift rank. Neither the exact incoming rank nor the induced second differential from source length 12 has been decided. The other unresolved source lengths and complete middle-charge equations remain mandatory.

## F4: stronger full third-order dual-domain bound

Retain the preceding same-dot and literal dotted exchange conditions and both homogeneous coefficients. Denote by A4 the previously identified four-ghost harmonic V_(0,0,2,1). The full nine-scalar flavour singlet has colour character given by the Schur functor of shape (3,3,3). In the symmetric two-species four-ghost domain consider the literal dotted raising derivation, which replaces one minus ghost by the identical plus ghost with its exterior insertion sign. Its fourth power maps into the full exterior eighth power of the 52-dimensional adjoint. Its kernel contains every dotted singlet. Its image is a Lie-colour submodule, and its fourth-power image is a quotient of the second-power image. Thus constraints from its fourth-power image can be combined with the independently certified second-power highest module, provided their irreducible types do not overlap.

The Weyl orbit of the four-root upper ideal given in CONTINUATION.md has 192 subsets. At the specific Dynkin weight (0,0,3,2), the enumeration of disjoint pairs gives three distinct exterior eight-root words. The fourth raising power of the sum of the two exchanged source words gives exactly 48 times each corresponding exterior word, up to its ordering sign. The literal exterior insertion implementation checks all three signs and nonzero coefficients. Distinct exterior words are independent. Hence the fourth-transfer image has weight multiplicity at least three there.

Compute the complete exterior-eight weight character by multiplying the exterior generating polynomial for all 48 roots and all four Cartan colours. The C++ implementation uses simple-root coordinates packed in radix 256. Each input coordinate has absolute value at most 4; each character product involves at most nine roots, so no two signed coordinates alias. The largest intermediate character has total coefficient sum bounded by 52^9, below signed 64-bit range. The scalar Schur character is independently generated by the elementary-symmetric Jacobi--Trudi formula
e3^3 - 2 e2 e3 e4 + e1 e4^2 + e2^2 e5 - e1 e3 e5.
The exact character dimensions are 752538150 and 321034823460, respectively. The Weyl denominator has 1152 terms. Only the following four highest labels in the entire exterior eighth power dominate (0,0,3,2), each with multiplicity one:

| Highest label | Weight multiplicity at (0,0,3,2) | Scalar multiplicity |
|---|---:|---:|
| (0,0,1,6) | 1 | 7 |
| (1,1,0,4) | 2 | 51 |
| (1,1,1,2) | 2 | 118 |
| (0,0,3,2) | 1 | 53 |

These are computed from the full exterior-eight character, Kostant partitions and the full scalar character. The five scalar multiplicities (including the earlier second-transfer module (0,2,1,2), of multiplicity 10) independently agree with the prior power-sum/Adams-character Racah--Speiser path.

The previous highest-vector witness already guarantees the first row as a submodule of the fourth-transfer image. Its weight multiplicity is only one, so at least two of the three independent weight directions must come from the remaining three types. For each of these types, twice its scalar multiplicity is at least 51 times its weight multiplicity. Their total contribution to the scalar-paired rank is therefore at least 51. The earlier second-transfer type (0,2,1,2) is distinct from all four listed types, so its ten scalar-paired directions count separately. Together with the first row this gives at least 7+51+10 = 68 independent necessary equations in the same-dot/exchange invariant dual domain, improving the previous 17.

The full classical target remains 658486-dimensional. The new upper bound on terminal covectors satisfying these necessary homogeneous constraints is 306184-68 = 306116, and the full classical rank is at least 352370. This uses only a lower bound on the literal transfer image; it is not a full spin, mixed-bracket or differentiated-scalar solve. Both compatibility rows and both homogeneous dual directions in the third-order augmented test are still retained. Their composed ranks, the complete inhomogeneous matter equations and the augmented row-space membership are not decided. Fourth-page survival is not inferred from the bound.

## Reproduction and review status

From this directory, with Python 3, SymPy, NumPy and a C++17 compiler:

    python -B mixed_marked_su3.py
    python -B review_mixed_su3.py
    python -B next_f4_bound.py

All three calculations completed locally on December 12. The preceding scalar rational eliminations and both modular replays were also rerun. The C++ full scalar character convolution, which did not complete in the prior checkpoint, now completes and agrees on the five tested highest-weight multiplicities. The character review and two-prime literal ghost review do not constitute an independent full augmented row-space solution. No cochain projector, symmetry-selection routine, rank-family recount, new prohibited rank scan or quarantined work was used. No canonical ledger change, reviewed merge, positive differential, physical protected-product comparison, instanton or chaos conclusion is claimed. Keep this as a draft checkpoint for further calculation and independent review.
