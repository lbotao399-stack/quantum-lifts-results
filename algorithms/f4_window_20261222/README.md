# A length-twelve first image and a nilpotent scalar in $F_4$

[Proof of dimensions](RANKS.md) · [All charges](data/native.csv.gz) · [Counts by level](data/levels.json) · [Replay](receipt.txt)

Consider the [relative Taylor complex](../n4_d2_20261219/WARD.md) of undeformed $\mathcal N=4$ SYM through $j=2(E+J_L)=27$, with energy $E$ and left spin component $J_L$. Write transposed Taylor row lengths as $A=1,B=2,\ldots$ and the number of letters as a subscript.

There is one nonzero multiplicity map,
$$
d_1\colon GCC_{12}\longrightarrow FBBB_{12},\qquad
(7,3,3)\longrightarrow(6,2,2,2).
$$
Its rank is one. It pairs 15 components at 26 and 90 at 27. The source is independent of all classical products and Taylor translations. Both target copies are proper products. A separate scalar class in $CCC_9$ survives this perturbative test even though it vanishes on **every commuting triple**.

## First image

Use the [ordered kernel](../g2_window_20261221/ARROW.md#ordered-first-kernel) on the one double letter and the ten spectator singles left after selecting its single partner. There are eleven choices of single. Transport the output slots through the spectators by the [adjoint exchange and split matrices](../adjoint_paths_20261222/README.md) with the quadratic Casimir from [casimir.py](casimir.py). Keep all incoming and outgoing columns.

| Space | Cochains | Incoming rank | Outgoing rank | Classical | Marked | Proper |
|---|---:|---:|---:|---:|---:|---:|
| $GCC_{12}$ | 969 | 705 | 259 | 5 | 4 | 4 |
| $FBBB_{12}$ | 151 | 149 | 0 | 2 | 2 | 2 |

[The full matrix](first.cpp) kills every incoming column after evaluation on the complete target annihilator. Append the images of a basis of all $969-259=710$ cycles to the incoming target matrix. Its rank increases from 149 to 150. The first nonzero dual evaluations are $-48$ modulo 251 and $43$ modulo 239 in their respective frames. The [incident ranks](RANKS.md) lift the kernels over the local rings. The four marked source classes have closed completions under the [ordered product assumptions](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). Thus the rational rank is bounded above and below by one.

In the native weights, the first two entries count dotted jets and the last three count odd flavours. At the lowest level start from $(0,0;3,3,3)$ and distribute four additional units over the three flavours. The first map subtracts one from each flavour and adds one to each dotted count. The counts from the full Taylor character at levels 26 and 27 are $\binom{6}{2}=15$ and $6\binom{6}{2}=90$.

## Independent generators

Besides the invariant hooks of degrees two, six, eight and twelve, the following lowest copies remain modulo positive products and Taylor translations.

| Type | First level | Components with all allowed translates through 27 | Formal fate |
|---|---:|---:|---|
| $DD_8$ | 16 | 6,717 | survives |
| $CCC_9$ | 18 | 1,284 | survives |
| $IC_{12}$ | 24 | 3,871 | survives |
| $FDC_{12}$ | 26 | 105 | survives |
| $HDA_{12}$ | 26 | 630 | survives |
| $GCC_{12}$ | 26 | 105 | first differential |

These 12,712 components account for the quotient by the sum of marked classes and proper products. A product containing one of them is counted separately in the proper-product space.

For the first possible nonzero order $r$ on any page, [Taylor covariance](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map) requires $t_3\ge2+r$, where $t$ is the source shape. Subtract $r$ from the first three rows and insert $r$ rows of length two ahead of the tail. The target length is $Y+1-r$ for initial length $Y$. Only $CCC,FDC,GCC$ can act and only at order one. The length-nine target from $CCC$ exceeds its total degree eight. The target from $FDC$ is $ECBB$ of length twelve and has zero cohomology. Thus only $GCC$ acts. Translation commutes with the ordered action up to its graded sign, and the page map acts by the product rule. The first pair begins at level 26, so no positive factor of it occurs through 27. This exhausts the possible actions at every later page, retaining all lower correction freedoms.

## Full counts

The native ledger includes the unit, every dotted jet and every allowed length.

| $j$ | Charges | Nonzero blocks | Classical | Marked | Proper products | Survivors |
|---|---:|---:|---:|---:|---:|---:|
| 24 | 475 | 1,431 | 187,997 | 181,936 | 185,771 | 187,997 |
| 25 | 510 | 1,662 | 311,502 | 300,186 | 308,514 | 311,502 |
| 26 | 615 | 2,043 | 514,485 | 493,581 | 510,591 | 514,455 |
| 27 | 660 | 2,346 | 846,784 | 808,496 | 840,610 | 846,604 |
| Through 27 | 4,763 | 13,358 | 2,140,953 | 2,058,019 | 2,118,255 | 2,140,743 |

In particular
$$
229\,448\,143-2\cdot113\,653\,595=2\,140\,953,\qquad
2\,140\,953-2(15+90)=2\,140\,743 .
$$

For this exceptional group the marked image means the basic invariant classes with their translates and products. No varying-rank homomorphism is assumed. The computations concern formal perturbative cohomology. Physical continuation and nonperturbative corrections are separate questions.

## Replay

Use Python with NumPy and python-flint, C++17, patch and Accelerate or OpenBLAS. Keep assertions enabled.

~~~sh
python3 -Bu verify.py
python3 -Bu replay.py smoke
python3 -Bu replay.py full
python3 -Bu ../adjoint_paths_20261222/control.py
~~~

The short run takes the relevant subdiagrams, the scalar evaluations and the full first map. The full run compares all multiplicities, representatives and parent routes in both fields. The last command rebuilds the first maps in Python with FLINT.
