# Two lowest classical copies in three colours

[Quantum survival of the triplet](../triplet/README.md) · [First-order lift of the singlet](../singlet/README.md)

[Search](../TEST.md) · [Classical ranks and separation](PROOF.md) · [Rebuild](verify.py) · [Run record](receipt.txt) · [Representatives and duals](data/)

In the undeformed relative $SU(3)$ complex there is a **new flavour triplet at level 38** and a **new singlet at level 42**, both of length twelve and charge conjugation $+1$. Here lowest means after quotienting by products of positive classes and all Taylor translations. The two compact weights, with dotted degrees first and flavour degrees last, are
$$
(0,0;7,6,6),\qquad(0,0;7,7,7).
$$
The level is twice the sum of the three flavour degrees in this sector. The triplet has the three permutations of the first weight. Its two-box Taylor translate to the singlet is nonzero and distinct from the new singlet. The [other known singlet at level 36](../../su3_d1_20261221/README.md) has length eleven and negative charge conjugation.

Use $A=1,B=2,\ldots$ for transposed Taylor row lengths. A copy counts one multiplicity of the indicated symmetry type. Here a stable class is the image of a class in the universal trace complex. A proper product may use any positive factors. The final column counts copies after removing the sum of proper products and all translations.

| Rows | Level | Flavour dimension | Classical copies | Stable | Proper | Outside proper | Lowest |
|---|---:|---:|---:|---:|---:|---:|---:|
| GFF | 38 | 3 | 2 | 1 | 1 | 1 | 1 |
| GGF | 40 | 3 | 2 | 1 | 1 | 1 | 0 |
| GGG | 42 | 1 | 3 | 1 | 1 | 2 | 1 |

At length eleven and negative sign, GGG has one further classical copy, a translate of the earlier FFF class. This one is a first-order source. [The proof](PROOF.md#the-negative-sign) transports the known nonzero image. These counts concern the indicated spaces. There is no census claim for the intervening levels.

## Selecting the two new classes

In the [positive-sign files](data/) read the columns from left to right. The first is a stable product at GFF and its translates at GGF and GGG. The second is the new class at GFF and its translates. The third at GGG is the new singlet. Each `.cycles.gz` contains representatives and the corresponding `.dual.gz` contains functionals in the same coordinates. After decompression read each packet header as the row code for the nonsingle letters, the number of coordinates, and the number of columns. Each subsequent row gives one entry of every column, in the signed [finite-colour path frame](../../su3_window_20261221/RANKS.md) modulo 251. Thus each dual file pairs with its partner to the identity. The last dual at each new type vanishes on all boundaries, proper products and Taylor translates.

For a rational representative at either new type, lift the free coefficients of its indicated column to centred integers in the unit-pivot construction of [the proof](PROOF.md#rational-witnesses). Only the pivot coefficients must then be solved for. The residues alone do not specify rational coordinates.

## Reproduce

Use the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce), with assertions enabled. The command below reconstructs the cochains in two fields, the relations, the actual cubic products, both translations, and the full pairing tests. It compares each exported file after decompression.

~~~sh
python3 -Bu verify.py
~~~
