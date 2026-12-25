# Starting from dotted targets in three colours

[Results for all 28 choices](transfer/DOTTED.md) · [Previous tests](DOTTED.md) · [Full level 36](../su3_window_20261221/level36/README.md) · [Positive differential](../../research-roadmap/README.md#u3)

Work backwards from the second target in the ordered relative $SU(3)$ complex. Use the [transposed Taylor rows](../su_windows_20261220/PROOF.md) with $A=1,B=2,\ldots$. For every source length $Y$ the first shift retains $Y$ letters and the second has $Y-1$. At the second target the incoming first images come from the middle diagram at **$Y-1$**. Test both charge conjugations.

These 28 choices follow the cochain character calculation and partial signed diagonal screen, before using new signed ranks. In particular the level-39 and level-42 tests include second targets with an excess over diagonal products in the same signed Euler count as the source. A sum alternating over lengths can miss pairs. Test the separate lengths, starting with the diagrams whose rows have length at most two at the second target.

| Level | Source | First shift | Second shift |
|---:|---|---|---|
| 37 | EEDAAA | DDCBAAA | CCBBBAAA |
| 37 | EEDBA | DDCBBA | CCBBBBA |
| 37 | FDDAAA | ECCBAAA | DBBBBAAA |
| 37 | FDDBA | ECCBBA | DBBBBBA |
| 37 | IDDA | HCCBA | GBBBBA |
| 38 | EDDAAAA | DCCBAAAA | CBBBBAAAA |
| 38 | EDDBAA | DCCBBAA | CBBBBBAA |
| 38 | EDDBB | DCCBBB | CBBBBBB |
| 38 | FFDB | EECBB | DDBBBB |
| 38 | HDDAA | GCCBAA | FBBBBAA |
| 38 | HDDB | GCCBB | FBBBBB |
| 39 | DDDAAAAA | CCCBAAAAA | BBBBBAAAAA |
| 39 | DDDBAAA | CCCBBAAA | BBBBBBAAA |
| 39 | DDDBBA | CCCBBBA | BBBBBBBA |
| 39 | GDDBA | FCCBBA | EBBBBBA |
| 40 | EEDBB | DDCBBB | CCBBBBB |
| 40 | FDDBB | ECCBBB | DBBBBBB |
| 40 | IDDB | HCCBB | GBBBBB |
| 41 | EDDAAAAA | DCCBAAAAA | CBBBBAAAAA |
| 41 | EDDBAAA | DCCBBAAA | CBBBBBAAA |
| 41 | EDDBBA | DCCBBBA | CBBBBBBA |
| 42 | DDDBAAAA | CCCBBAAAA | BBBBBBAAAA |
| 42 | DDDBBAA | CCCBBBAA | BBBBBBBAA |
| 42 | DDDBBB | CCCBBBB | BBBBBBBB |
| 45 | DDDBBAAA | CCCBBBAAA | BBBBBBBAAA |
| 45 | DDDBBBA | CCCBBBBA | BBBBBBBBA |
| 48 | DDDBBBAA | CCCBBBBAA | BBBBBBBBAA |
| 48 | DDDBBBB | CCCBBBBB | BBBBBBBBB |

A signed split bound matching a diagonal minor rules out any image by the [restriction theorem](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). In the remaining spaces test lowerings to earlier diagrams, products and all first images. A new nonzero map requires a surviving source, the full affine first correction, both ordered terms and an independent pairing after removing all lower images. Neither an excess nor a product relation suffices.

## The level-42 singlet

[The signed calculation](transfer/RECTANGLES.md) finds one new classical generator at BBBBBBBB with nine letters and negative charge conjugation. Its nonzero Cartan restriction excludes every incoming perturbative differential. Its quadratic product gives the eleven-letter class at BBBBBBBBB.
