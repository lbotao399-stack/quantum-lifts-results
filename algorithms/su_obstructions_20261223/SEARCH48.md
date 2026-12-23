# Undotted and product tests after IGG

[Previous test](LEVEL46.md) · [Sign diagnostic](LEVEL44.md) · [Required witness](../../research-roadmap/README.md#u3)

In the ordered relative complex for $SU(3)$ use transposed Taylor row lengths $A=1,B=2,\ldots$. The signs specify charge conjugation. This records further choices after exploratory character counts and diagonal restriction, before using new outgoing split ranks at these undotted sources.

| Level | Sign | Source | First shift | Second shift |
|---|---|---|---|---|
| 46 | $-$ | IHF | HGEB | GFDBB |
| 48 | $-$ | HHH | GGGB | FFFBB |
| 48 | $+,-$ | IHG | HGFB | GFEBB |
| 48 | $-$ | JGG | IFFB | HEEBB |

At IHF the three signed differences after subtracting translates are $-1,-3,1$. Start with even lengths there. At the three new level-48 tops compare translates and products of [the two first lifts at 44](transfer/README.md) with products using the [earlier singlet](singlet/README.md). The sign test does not determine lengths. Keep both signs at IHG. Check the lower sources of every translate, including the [negative fifteen-plet](transfer/FIFTEEN.md).

At negative IHF the [two fourteen-letter copies](transfer/IHF.md) are products of surviving classes. Their prefixes also give surviving products at HFE, HFF and HGF.

At HHH there are [three negative singlets at thirteen letters](transfer/HHH.md). Two translations have independent first images. The remaining lowest line is a new classical generator. Its [first image is independent](transfer/HHH.md#the-full-first-map), so the first kernel is zero.

The [fourteen-letter calculation](transfer/ADJOINT.md) gives two negative adjoints and six negative decuplets, all products of lower survivors. In the positive adjoint it reduces the first map to one product involving the level-42 singlet. Its twelve-letter first target at FFFB is spanned by 29 stable products.

## A possible role of first division

A separate search starts from the [negative first image at 36](../su3_d1_20261221/README.md) and the [positive product relation at 36](../su_quantum_20261221/singlet/README.md). A product of a lifting source could have zero first image if multiplication puts its image into a classical trace relation. The first quantum correction to that relation can then enter the second obstruction. To test this possibility in negative sign, consider
$$
\begin{array}{c|ccc}
j & Y=15 & Y=15 & Y=14\\ \hline
48 & \mathrm{FFFBB}&\mathrm{EEEBBB}&\mathrm{DDDBBBB}\\
50 & \mathrm{GFFBB}&\mathrm{FEEBBB}&\mathrm{EDDBBBB}.
\end{array}
$$
In the first row the skew shape from CCCBBB to EEEBBB is a rectangle with three rows of length two. A multiplier would have to come from BBB at length five, which vanishes in the [census](../su3_window_20261221/level36/data/su3-36.json.gz). In the second row the corresponding skew shape is CBB, which has one stable class at five. The skew shape from FFF to GFFBB allows CB and BBA at four letters, each of multiplicity one in stable cohomology. This only tests compatibility of the diagrams. Check the actual maps, all translation relations and all other possible images before attributing a differential to such a product.

The [quadratic and cubic annihilator calculation](transfer/ANNIHILATOR.md) now excludes this particular product mechanism in the second row. Both four-letter factors have an untranslated quadratic in every term. Its product with the level-36 source lifts through second order.

For any positive result retain the full first correction freedom, all intermediate diagrams, the separate ordered second term and the iterated contribution. Verify a detecting functional on the full quotient. A division in the product algebra alone cannot establish a differential.
