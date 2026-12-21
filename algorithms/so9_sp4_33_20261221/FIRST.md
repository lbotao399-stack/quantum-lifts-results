# The 76,260 first pairs

[All 97 arrows](data/first.csv) · [Endpoint ranks](data/comparison.csv) · [Longer products](probes.cpp) · [Projection tests](probes.txt) · [Reproduction](README.md#replay)

Use the same [page hypotheses](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map), [diagonal vanishing theorem](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) and [closed trace products](../su_quantum_20261221/SATURATION.md) as in the [calculation through 31](../so9_sp4_window_20261221/FIRST.md). For transposed Taylor row lengths $t$ with $A=1,B=2,\ldots$, letter count $Y$ and order $r\ge1$, the destination is
$$
(t_1-r,t_2-r,t_3-r,\underbrace{2,\ldots,2}_{r},t_4,\ldots)_{Y+1-r},\qquad t_3\ge r+2 .
$$

## Lower bounds from the orthogonal current

The [two Hessians](../so9_sp4_window_20261221/FIRST.md#two-degree-eleven-sources-of-length-ten) with coefficients $-84,-30$ supply one copy each at $DBBB,BBBBB$ at length ten. Add every admitted vertical strip. Their translates cannot lose rank since the two inputs start at minimum degree at this length and are nonrows. These are independent by the same lowering identity on their direct sum.

Multiply either line by a scalar quadratic and translate both factors. At length twelve start with $FBBB,EBBBA,DBBBB,BBBBBB$, and at excess one include the extra $DDBBA,EDBB$ functionals. Use the [rational exchange recursion](../so9_sp4_window_20261221/FIRST.md#propagation-to-excess-two) through **three** successive steps. The level bound on a first target gives $2d+2\le33$ for Taylor degree $d$. This exhausts the degrees $12,13,14,15$ needed here. Both seminormal actions and both choices of coordinates at $DBBBB$ give the same ranks. At each step the program checks symmetry of the two quadratic slots and alternation of the separate strings of translations.

## Length fourteen

A second scalar quadratic gives $HBBB,GBBBA$ and now $FBBBB$. At the last type there are five scalar duals. Restriction to identities has rank four. On its kernel the product with the $DBBB$ line is nonzero through both $DBBBB$ and $FBBB$. These claims follow by [deleting the two circles](probes.txt) with their multiplicities in reverse order.

At degree fifteen keep the products and total translations in one matrix. For an output $u$ first remove a vertical pair to get $w$, then add one box to $w$ to get a scalar input $t$. Apply the exterior-pair operation to the scalar dual. Its projection onto the ten-edge identity complex gives the open and the one-hook restrictions of [the orthogonal calculation](../so9_window_20261221/RESTRICTION.md). Keep also the following rows of the evaluation on stable traces.

* Take the hook of shape $(4,1)$ with the $DBBB$ first line.
* Take the hook $(2,1)$ with the first products $FBBB,EBBBA,DBBBB$. Delete the quadratic and evaluate on the $DBBB$ line.
* For the total translation, contract the exterior pair against the final added slot and reinsert the resulting singleton on its scalar circle. Use the two quadratic deletions through $FBBB$ on each of $HBBB,GBBBA,FBBBB$.

Every tested product is a first image by the page derivation and translation identity. In `contract_hook` the last contraction is computed by splitting the alternating pair, projecting onto the horizontal strip and adding the circle back. A second computation checks every contraction before deletion. Only the original $t$ can survive. For a removable box $t/w$, average the conjugates of the projection onto the $w$ summand of the restriction to $S_{13}$, the permutations of thirteen slots. The fourteen conjugates are indexed by the removed slot. Their sum commutes with $S_{14}$. On the irreducible $t$ its trace is $14\dim(w)$, where the dimensions count standard tableaux. Thus the answer is the original vector times
$$
\frac{14\dim(w)}{\dim(t)}
$$
times the coefficient of the branch through $t$ in the alternating pair. If $t$ is absent on removing one box from $u$, the contraction vanishes.

| Output | Dual columns | Restriction rank | Product rank on kernel | Including total translations |
|---|---:|---:|---:|---:|
| GCCB | 71 | 18 | 1 | 1 |
| GCBBA | 84 | 26 | 3 | 4 |
| HBBBA | 51 | 17 | 2 | 4 |
| FDBBA | 77 | 32 | 2 | 2 |
| FCCBA | 44 | 11 | 1 | 1 |
| HCBB | 87 | 34 | 1 | 2 |
| IBBB | 38 | 17 | 0 | 1 |

The restriction rank is the entire independently computed dimension of $H^{14}(I)$ for the orthogonal trace ideal $I$ in each row. Its kernel lifts over the local ring. The last column therefore gives rational lower bounds. Both primes give every listed rank.

## Upper bounds

At each diagram subtract the stable image from the classical multiplicity at the source. All but seven lower bounds equal this difference. For each exception the target is entirely stable. The four-plane test bounds the image by the classical target multiplicity minus its diagonal rank. Each lower bound reaches that difference.

| Source at $Y=12$ | Outside stable | Target | Target minus plane rank | First rank |
|---|---:|---|---:|---:|
| FCCB | 4 | EBBBB | $3-0$ | 3 |
| FDCB | 9 | ECBBB | $24-16$ | 8 |
| GCCAA | 6 | FBBBAA | $33-28$ | 5 |
| GCCB | 4 | FBBBB | $11-8$ | 3 |
| DCCBB | 3 | CBBBBB | $1-0$ | 1 |
| CCCBBA | 2 | BBBBBBA | $1-0$ | 1 |
| FCCBA | 8 | EBBBBA | $14-7$ | 7 |

All incoming images lie in the stable span. In particular
$$
EDDB_{12}\xrightarrow{\,6\,}DCCBB_{12}\xrightarrow{\,1\,}CBBBBB_{12},
\qquad 17-6-1=10,\qquad 10-(14-6)=2 .
$$
Each remaining orthogonal source has third row three, excluding $r\ge2$. In the [symplectic table](../sp4_33_20261221/README.md) only two positive shifts from outside the stable span have nonempty targets. Both are first shifts. The 28 copies of $FBBBAA_{12}$ from $GCCAA_{12}$ inject on the diagonal. The source $GCCB_{11}$ for $FBBBB_{11}$ is a second translation of $GBBB_{11}$. The latter has third row two and hence zero first image. Translation gives zero on the entire copy.

The [weight expansion](receipt.txt) tests the shifted multiplicity at both endpoints separately. The orthogonal first ranks in increasing length order are $14\,118,58\,276,3\,866$. No equality with symplectic counts enters the rank argument.
