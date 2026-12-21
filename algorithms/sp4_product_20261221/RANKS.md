# All three adjacent spaces

[Result](README.md) · [Symplectic minors](ranks.py) · [Independent branching and parent pairing](partners.py)

Use the [native charge equations](../su3_window_20261221/PHYSICAL.md#complete-harmonic-spaces). The supercharge preserves each $R_i+J_L$, the dotted spin $J_R$ and the level $j$. Here the three conserved charges are $(8,3,3)$ and $J_R=0$. For the common dotted count $s$ and length $Y$ the complete flavour-first list is

$$
(\theta_1,\theta_2,\theta_3;n_+,n_-)=(8-s,3-s,3-s;s,s),\qquad
Y=14-s-2J_L,\qquad 0\le s\le3.
$$

The numbers below are compact highest multiplicities. The middle column of each group is the tested space. The other two are the full incoming and outgoing spaces.

| $s$ | $SO(9)$, $2J_L=3$ | $2J_L=2$ | $2J_L=1$ | $Sp(4)$, $2J_L=3$ | $2J_L=2$ | $2J_L=1$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 86 | 0 | 0 | 84 | 0 |
| 1 | 512 | 0 | 179 | 512 | 1 | 178 |
| 2 | 0 | 442 | 0 | 0 | 441 | 0 |
| 3 | 61 | 0 | 27 | 61 | 0 | 26 |
| Total | 573 | 528 | 206 | 573 | 526 | 204 |

## Nine colours

At each weight subtract raising by each positive root of the flavour and dotted groups by multiplying the four Weyl factors. [ranks.py](ranks.py) uses the raw [length table](../so9_window_20261221/data/so9.csv.gz). [partners.py](partners.py) removes the two vertical and three horizontal strips of each [diagram](../so9_window_20261221/data/so9.json.gz) and repeats the subtraction on these characters. The two additional classes in the middle occur at transposed Taylor types $(8,3,3)$ of length 12 and $(6,3,3)$ of length 10. Every incoming class is stable. Both outgoing spaces are also stable, with one direction in each killed by restriction to diagonal jets.

## Eight symplectic colours

Let $C$ denote stable traces with the reversal signs, $I$ the kernel of evaluation at $Sp(4)$ and $Q_0$ the classical charge. The stable trace complexes are the same for both groups. Use the [symplectic character calculation](../sp4_discovery_20261204/CLASSICAL_METHOD.md) for the dimensions of $C/I$, including all finite colour relations. [endpoints.py](endpoints.py) polarizes the ten-end Pfaffian and closes the five paths in every one of $9\cdot7\cdot5\cdot3=945$ matchings. Unmarked closed traces are spectators. The paths used need only give lower bounds. A path reversal has the symplectic sign together with the permutation of the odd component fields. The [literal implementation](tape.cpp) applies the divided Taylor split at every position. The label code is $40n_++8n_-+$ the three-bit flavour subset. The three highest-root tests on the projected rows impose the two simple flavour raisings and the dotted raising.

For a source in $I_Y$ take the rank of $Q_0$ and, where needed, of the map obtained by adjoining commuting coefficients to $Q_0$. Commuting coefficients are the signed, graded symmetric words **in each trace separately**, retaining all distinct products before imposing a finite number of planes. They kill every stable boundary. On stable cohomology these coefficients separate classes by the [circle calculation](../transfer_20261212/SP.md#2-stable-calculation-by-cyclic-configurations). Each compressed column used in a minor is a fixed integer linear test on the uncompressed words. Collisions can only lower its rank. The highest-weight projector denominators are units at 1,000,003. A nonzero determinant there gives a rational lower bound.

| $s$ | $Y$ | $\dim I_Y$ | Rank on $I_Y$ | Augmented lower bound | $\dim H^Y(I)$ | Rank into $H^Y(C)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 10 | 16 | 16 | | 0 | 0 |
| 0 | 11 | 132 | 116 | | 0 | 0 |
| 0 | 12 | 311 | 184 | 195 | 11 | 11 |
| 0 | 13 | 242 | 58 | | 0 | 0 |
| 0 | 14 | 59 | 0 | 1 | 1 | 1 |
| 1 | 10 | 172 | 171 | 172 | 1 | 1 |
| 1 | 11 | 526 | 355 | | 0 | 0 |
| 1 | 12 | 589 | 189 | 233 | 45 | 44 |
| 1 | 13 | 189 | 0 | | 0 | 0 |
| 2 | 10 | 105 | 98 | 105 | 7 | 7 |
| 2 | 11 | 156 | 58 | | 0 | 0 |
| 2 | 12 | 63 | 0 | 5 | 5 | 5 |
| 3 | 10 | 4 | 1 | 4 | 3 | 3 |
| 3 | 11 | 1 | 0 | | 0 | 0 |

Below length ten there are no identities. Every nonzero $Q_0$ lower bound in the table is sharp by $Q_0^2=0$ and saturation of an incident row. For instance $171+355=526$, $189=189$. At a terminal length the map is zero and the test uses commuting coefficients alone. The two terminal minors at $(s,Y)=(0,14),(2,12)$ have determinants $259260,766848$ respectively modulo 1,000,003.

Subtracting the $Q_0$ rank from each augmented bound gives the indicated rank into stable cohomology as a lower bound. All exhaust the domain except $233-189=44$ on $589-355-189=45$. There the [parent](../sp4_discovery_20261204/README.md) supplies a nonzero element of the kernel, through the connecting map from length eleven. Its full pairing is rechecked in [partners.py](partners.py). That kernel therefore has dimension exactly one.

At length $Y$ subtract the last column from $\dim H^Y(C)$ and add the kernel at $Y+1$. For example at $s=1$,

$$
513-1=512,\qquad 0+45-44=1,\qquad 222-44=178 .
$$

At $s=2$ the tested dimension is $448-7=441$ and at $s=3$ the length-ten target has dimension $29-3=26$.

## Products on four planes

[products.py](products.py) takes the scalar generators through degree eight, their polarizations and all one- and two-slot translations needed in these rows. Both translations on one factor and one on each of two factors are included. The divided dotted translation contributes the new dotted degree. A flavour translation has its ordered exterior sign. Apply the compact projection before testing the stable commuting coefficients and again evaluating on four diagonal planes. On each plane an even-length trace contributes twice its monomial. [cartan.py](cartan.py) separates assignments by distinct planes and includes every collision with its odd signs.

| $(s,Y)$ | Stable before evaluation | Rank on four planes | Image in $SO(9)$ | Image in $Sp(4)$ |
|---|---:|---:|---:|---:|
| $(0,12)$ | 95 | 84 | 85 | 84 |
| $(1,12)$ | 222 | 178 | 179 | 178 |
| $(2,10)$ | 448 | 441 | 441 | 441 |
| $(3,10)$ | 29 | 26 | 27 | 26 |

The independent product minors attain all four universal dimensions. The lower bounds on four planes attain the corresponding symplectic image dimensions. The same diagonal polynomials apply to both groups since the extra orthogonal line has eigenvalue zero. This fixes all four diagonal ranks over the rationals.
