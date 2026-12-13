# Three complete zero second-differential columns at level 29

The full second-page map has rank zero, in both conjugation parities, for each of the following length pairs in the registered ordinary-charge chain:

`(1,0,7,4,2)` → `(2,1,6,3,1)` → `(3,2,5,2,0)`.

Tuple order is the two dotted charges followed by the three flavour charges: `n_plus, n_minus, theta_1, theta_2, theta_3`.

| Source length | Target length | Complete source cochains | Complete first-correction cochains | Complete target cochains | Induced second-differential rank |
|---:|---:|---:|---:|---:|---:|
| 10 | 9 | 63259 | 250124 | 110708 | 0 |
| 11 | 10 | 73490 | 266325 | 59800 | 0 |
| 12 | 11 | 49259 | 158079 | 16141 | 0 |

Every entry retains both parities; the JSON gives their separate dimensions and also the complete equation and second-correction spaces. The decisions include every homogeneous first correction and every earlier-page image. No projector is constructed. The exact classical dimensions at these nonterminal lengths are not needed or asserted.

Source lengths 13 and 14 were already decided: the full target at length 12 has zero classical cohomology, and length 13 has no target cochain. The remaining source lengths in this chain are therefore **7, 8, and 9**. This is a complete negative decision on three additional length columns, not a positive second differential or a completed charge-chain census. The score change is zero.

## Complete image exclusion

The existing [second reverse Taylor certificate](../su3_second_reverse_ward_20261207/README.md) proves the full second-page Taylor intertwining identity through seven active input slots. Its descent proof explicitly treats arbitrary first corrections, the complete incoming first-page boundary quotient, all finite-colour identities, and every weight of the polynomial Taylor modules. In particular it does not require selecting classical representatives or a complement to lower images.

For target degree 12 and target length 9, 10, or 11, the required slot bounds are:

| Target length | Second-order active triples | First-correction active pairs | Incoming first-page boundaries of the source |
|---:|---:|---:|---:|
| 9 | 7 | 6 | 7 |
| 10 | 6 | 5 | 6 |
| 11 | 5 | 4 | 5 |

All are within the inherited first-order nine-slot and second-order seven-slot certificates. The source degree is 14 and its length is one greater than the target length. The first correction has degree 13 and the target length. Incoming first-page boundaries of the source have degree 15 and the source length. The bounds apply across the entire Taylor module, including its weights outside the original level window.

The full polynomial highest-weight test enumerates all 130 degree-14 source diagrams satisfying the two-even/three-odd hook condition. There are exactly five degree-12 target diagrams compatible with the native second-order weight shift:

| Source diagram | Target diagram | Number of target rows | Multiplicity of the actual target weight `(3,2,5,2,0)` |
|---|---|---:|---:|
| `(5,3,3,3)` | `(7,5)` | 2 | 0 |
| `(4,4,3,3)` | `(6,6)` | 2 | 0 |
| `(4,3,3,3,1)` | `(6,5,1)` | 3 | 0 |
| `(3,3,3,3,2)` | `(5,5,2)` | 3 | 0 |
| `(3,3,3,3,1,1)` | `(5,5,1,1)` | 4 | 0 |

The last three Taylor labels are odd labels. In a polynomial supertableau an individual odd label occurs at most once in each row. Thus its exponent cannot exceed the number of rows. The actual target requires five copies of its first odd label, while all five possible image diagrams have at most four rows. It is absent from the whole possible image, independent of the multiplicities or classical cohomology of those diagrams.

The program checks this twice: complete semistandard supertableau enumeration, and coefficient extraction from the supersymmetric Jacobi--Trudi determinant. It also checks that both implementations return multiplicity one on the highest weight of every diagram, fixing their convention. Consequently the induced second differential vanishes at the stated ordinary weight on the full second page. Vanishing is modulo both classical boundaries and the full first-order image; no particular homogeneous first correction is fixed.

The independent review by the parallel physical-products reviewer checked the slot bounds, the inherited page-quotient descent, and the complete odd-label exclusion. It found no missing source or correction hypothesis. The inherited exact polynomial tensor-module setting is unchanged.

## Fresh native five-slot replay

For the specifically requested source-length-12 to target-length-11 column, a new direct rational replay checks every required active symbol:

| Quantity | Exact count |
|---|---:|
| Admissible letter multisets | 5 |
| Two-input colour assignments | 64 |
| Three-input colour assignments | 1984 |
| Total assignments | 2048 |
| Rational output-coordinate equations | 12288 |
| Nonzero composite coefficients before summing | 24576 |
| Nonzero residuals | 0 |

All eight traceless colours are retained. The four composites are expanded separately. The two composites involving the bare second-order kernel vanish in this five-slot symbol domain by their native charge support; both first-order composites have 12288 nonzero coefficients and cancel exactly. This does not assume that a second-page differential is merely the bare second-order kernel.

The first-order coefficient packet, all native kernel hashes and the second-order implementation are the inherited ones. One missing public native file is recovered verbatim from commit `0b2e1a6724361fb2666089bfbe0c1a36a23d48a1` at `algorithms/su3_j30_classical_ranks/bmn_return/reverse_ward.py`; its SHA-256 is `8dbe07ccc7c5a3da26b50e46e7cdb35af607bfde766232cd9f4ab9ac4246a390`. It is stored in `inputs/reverse_ward.py`, and all hashes are checked before it is imported. No coefficient is fitted or changed. The replay uses one processor with an explicit elapsed cap; actual resource measurements are recorded in `ward_five.json`.

## The terminal middle column was already exactly known

The public [maximal-length theorem](../su_full_jet_census_20261206/README.md#all-maximal-length-classes-and-their-perturbative-fate) already settles all three terminal spaces. The complete native adjacent-interchange relations identify the invariant trace quotient with the signed colour-orbit algebra; the finite-colour antisymmetrizer proves spanning and the distinct-colour triangular argument proves independence. All such classes are permanent under the inherited pagewise restriction theorem. No cochain projector is used in this proof.

| Ordinary charge | Terminal length | Complete native dimension | Classical and permanent dimension | Exact incoming classical rank |
|---|---:|---:|---:|---:|
| `(1,0,7,4,2)` | 14 | 2727 | 40 | 2687 |
| `(2,1,6,3,1)` | 13 | 6118 | 19 | 6099 |
| `(3,2,5,2,0)` | 12 | 1665 | 0 | 1665 |

The archived `su3-maximal-length.json` contains these exact entries.

The source's 40 classes have positive conjugation parity; the middle's 19 have negative parity. The incoming ranks in negative and positive parity, respectively, are `(1274,1413)`, `(3012,3087)`, and `(811,854)`.

The independent character calculations are `(240 + 3·0 + 2·0) / 6 = 40`,

`(112 + 3·0 + 2·1) / 6 = 19`,

`(0 + 3·0 + 2·0) / 6 = 0`.

A separate exact implementation imposes the two permutation-generator equations on the entire traceless diagonal polynomial space. It constructs no average operator. The dimensions and rational ranks are `240−200=40`, `112−93=19`, and `0−0=0`. This verifies the three character counts independently.

Thus PR18's middle-terminal bound 521 is valid but strictly weaker than an existing exact result: `19 <= 521`, and `6099 >= 5597`. Recovering this historical result earns no new credit. More significantly, that length-13 middle space is not the length-11 first-correction space relevant to the source-length-12 second differential; the latter is covered by the full map decision above.

## Reproduction

From the repository root, with Python 3 and python-flint:

```sh
python -B algorithms/su3_to80_20261213/ward_five.py --output algorithms/su3_to80_20261213/ward_five.json --seconds 180
python -B algorithms/su3_to80_20261213/complete_columns.py --output algorithms/su3_to80_20261213/complete_columns.json
```

The runtime needs the public pinned native files listed by `second_reverse_ward.py`, including the normal `fortuity.bmn` import dependency. The missing historical reverse-Ward source is supplied here with its original hash. The original seven-slot and first-order receipts remain the inputs for the inherited wider scope. No higher-slot identity, full classical census, positive differential, physical energy, instanton or chaos result is asserted.
