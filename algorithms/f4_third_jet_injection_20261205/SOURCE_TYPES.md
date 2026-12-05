# Native covariant frames for the level-36 maps

Keep the third jet, the second jet or the two exterior second jets independent. With one marked jet, its 52 colour coefficients form a covariant polynomial in the four first jets. The native third and second jets carry respectively the third and second exterior powers of the four-dimensional flavour space. The vertical-strip rule gives the first two rows below.

For two second jets, exchanging the ordered marks changes the total sign. The symmetric colour coefficients therefore have alternating pair flavour, of shape $(2,1,1)$. The alternating colour coefficients have symmetric pair flavour, of shapes $(2,2)$ and $(1,1,1,1)$. These statements concern exchange of the two *external marks*. All 52 native colours are retained.

| Marked sector | First-jet flavour and native multiplicity | Total |
|---|---|---:|
| One third jet | $(4,3,3,1)$ gives 670, $(3,3,3,2)$ gives 234 | 904 |
| One second jet | $(4,4,3,1)$ gives 1851, $(4,3,3,2)$ gives 1869 | 3720 |
| Two second jets, symmetric colour | $(4,3,2,1)$ gives 2456, $(3,3,3,1)$ gives 656, $(3,3,2,2)$ gives 714, $(4,3,3)$ gives 604 | 4430 |
| Two second jets, alternating colour, flavour $(2,2)$ | $(4,3,2,1)$ gives 2417, $(4,2,2,2)$ gives 858, $(4,4,2)$ gives 749 | 4024 |
| Two second jets, alternating colour, flavour $(1,1,1,1)$ | $(3,3,3,1)$ gives 649 | 649 |

Every coupling to the required ordinary flavour $(4,4,4,2)$ occurs once. For each permutation of the first-jet slots, retain the original colour-singlet trace after appending one fixed point per marked colour. For two marks append either two fixed points or the transposition and take their signed character average. The [character calculation](inventory.py) recovers $4430+4024+649=9103$ and $904+9103=10007$.

The prospective middle-basis calculation will build each of the 1851 and 1869 covariants with all native test-variable coefficients, using signed first-jet columns, ordered traces and complete Albert contractions. Each accepted basis requires an original-coordinate minor, a highest-weight coupling to the marked jet and a separate reconstruction. The exterior predecessor and the intersections of the different images still require the actual differential.
