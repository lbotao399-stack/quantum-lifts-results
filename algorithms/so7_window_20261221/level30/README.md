# The same marked algebra through level 30

[Classical proof](RANKS.md) · [First maps and relations](RING.md) · [Charge counts](data/levels.csv) · [Mixed products](../../so7_sp3_mixed_20261223/README.md) · [Replay](receipt.txt)

In the [ordered relative theory](../../n4_d2_20261219/WARD.md) of undeformed four-dimensional $\mathcal N=4$ super Yang–Mills theory, compare $SO(7)$ with $Sp(3)=USp(6)$ through $j=2(E+J_L)=30$. Here $E$ is radial energy and $J_L$ the left magnetic spin. Extend the [paired calculation through 29](../../so7_sp3_29_20261221/README.md) using the [symplectic level 30 calculation](../../sp3_window_20261221/level30/README.md).

| Dimensions including descendants | $SO(7)$ at 30 | $Sp(3)$ at 30 | $SO(7)$ through 30 | $Sp(3)$ through 30 |
|---|---:|---:|---:|---:|
| Classical cohomology | 8,218,712 | 8,210,142 | 20,642,218 | 20,623,082 |
| First pairs | 4,285 | 0 | 9,568 | 0 |
| Survivors | 8,210,142 | 8,210,142 | 20,623,082 | 20,623,082 |
| Leading marked image after first pairs | 8,208,550 | 8,206,605 | 20,620,824 | 20,616,249 |
| Gains from one division | 1,043 | 2,988 | 1,388 | 5,963 |
| Laurent image | 8,209,593 | 8,209,593 | 20,622,212 | 20,622,212 |
| Outside the Laurent image | 549 | 549 | 870 | 870 |

The [full magnetic table](data/physical.csv.gz) has 51,784 charge positions. The 1,668 classical dimension differences disappear after the state differential. There remain 841 differences of leading marked ranks. The **same constant expressions** span the two Laurent kernels, of dimension $26\,258\,690-20\,622\,212=5\,636\,478$. Thus fixing the polarized traces and all their translated hooks gives a well-defined isomorphism of the marked subalgebras. The regular orders differ. The 870 count includes weights and translates. The first products with the complementary classes require a separate tensor calculation.

Use [native blocks](data/so7.csv.gz) for the 86,135 length rows and [state pairing](data/native.csv.gz) for the two ends. [Compact decomposition](physical.py) independently expands every highest weight back to its full magnetic character. Its [partner tests](data/partners.csv) allow also zero and reverse shifts. After the diagonal test six orthogonal and seven symplectic possibilities remain in this larger comparison. No nonperturbative maps, physical metric, or transformation between finite couplings have been inferred.

## Reproduce

From this directory with assertions enabled use Python 3.10 or later, python-flint, NumPy, C++20, zlib, patch and Accelerate or OpenBLAS. The first two commands verify the stored bounds and both charge expansions. The remaining commands reconstruct the independent minors and common relations.

~~~sh
python3 -Bu verify.py
python3 -Bu physical.py
python3 -Bu replay.py
python3 -Bu remainder.py
python3 -Bu relations.py
python3 -Bu finite.py
python3 -Bu ../../sp3_window_20261221/level30/planes.py
~~~
