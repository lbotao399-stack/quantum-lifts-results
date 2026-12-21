# The first $SU(3)$ and $SU(4)$ classes survive the product test

Use [the signed windows](../su_windows_20261220/README.md) and their [perturbative survival](../su3_window_20261221/PHYSICAL.md#all-physical-partner-shifts). In these two smaller windows no torsion occurs.

## Conserved charges

At $C=-1$, $2J_L=3$, $J_R=0$ take the flavour highest weights of $R_i+J_L$ to be $(2N-2,4,4)$. With $s$ copies of each dot, in dotted-first order,
$$
(s,s;2N-2-s,4-s,4-s),\qquad
Y=2N+3-s,\qquad j=4N+12 .
$$
Here $R_i$ are the three internal charges and $J_L,J_R$ are spin weights. For $N=3,4$ the flavour representation has dimension one and six respectively. As in [counts.py](counts.py), multiply the full weight character by the product of the factors $1-e^{-\alpha}$ over the positive roots and extract the weight. The entries give classical multiplicity and stable multiplicity.

| Group | $s=0$ | $s=1$ | $s=2$ | $s=3$ | $s=4$ | Total |
|---|---:|---:|---:|---:|---:|---:|
| $SU(3)$ | 1, 1 | 0, 0 | 26, 25 | 0, 0 | 0, 0 | 27, 26 |
| $SU(4)$ | 30, 30 | 0, 0 | 771, 770 | 0, 0 | 12, 12 | 813, 812 |

For the extra class at $s=2$ only $s=0$ can give a lower input of the correct sign. A division by $\hbar^2$ would be necessary. The [translation and shear test](SATURATION.md) leaves only DDD at length nine or FDD at length eleven. In three colours through level 30 every other extra class is either a descendant of the seven-letter class or R-007 at zero dots. No division of positive order can produce a leading class with zero dots.

## Number of needed relations

At zero dots use three ordinary auxiliary labels. A scalar trace of length $m$ with $h$ different translations has character the hook $(m,1^h)$ and parity $h\bmod2$. The graded symmetric algebra on $2\le m\le N$ gives the free multiplicities. In [counts.py](counts.py) the logarithmic length derivative of its character uses a cycle of length $l$ on this hook with factor $m(-1)^{h(l-1)}$. The permutation character expansion replaces each power sum of index $i$ by the power sum of index $li$. Divide the convolution by the total length $Y$. This gives exact rational character counts, independently of the generator basis.

Subtract the translates by the [vertical strip formula](../su_windows_20261220/PROOF.md#taylor-lowering). Every subdiagram in the calculation at the stated $Y$ is a nonrow. The map from free to finite sends the translated subspace onto the translated subspace.

| $N$ | Free | Finite | Translated free | Translated finite | Relations left modulo translations |
|---|---:|---:|---:|---:|---:|
| 3 | 9 | 1 | 6 | 0 | $(9-1)-(6-0)=2$ |
| 4 | 139 | 30 | 108 | 18 | $(139-30)-(108-18)=19$ |

## Products of lower relations

[algebra.py](algebra.py) uses the translations of a polarized monomial. At weight $w$, total symmetry of the first derivative gives the relation with coefficients $w_i$ among the possible differentiated traces. Anticommuting additional translations eliminates one active index. Choose the first active index in one test and the last in the other. Multiply into graded monomials and quotient by the two simple flavour lowering images and all three translation images. The raw weight dimensions, highest dimensions and translated quotients are
$$
559\longrightarrow9\longrightarrow3,\qquad
4738\longrightarrow139\longrightarrow31.
$$
The character calculation fixes both ranks in characteristic zero.

On lower weights [tests.py](tests.py) evaluates diagonal traceless jets. The final colour entry is minus the sum of the others. The three exterior test variables retain the full odd signs. One calculation distributes the ordered translations among the individual fields. The other differentiates the ordinary scalar monomial and uses the first and second derivatives and the three-variable determinant. Each evaluation rank reaches the known *finite stable* dimension in its weight. Consequently its kernel is precisely the lower relation space. The lower kernels lift by unit minors. Chosen sample points only witness rank lower bounds.

Multiply each relation by the scalar of complementary weight, then apply the two quotients above. The table gives ranks in the first order of elimination.

| $N$ | Lower weight | Free weight space | Evaluation rank | Cumulative image |
|---|---|---:|---:|---:|
| 3 | $(4,4,2)$ | 75 | 39 | 1 |
| 3 | $(4,4,1)$ | 9 | 7 | 2 |
| 4 | $(6,4,2)$ | 420 | 287 | 12 |
| 4 | $(6,4,1)$ | 61 | 45 | 15 |
| 4 | $(5,4,3)$ | 821 | 532 | 17 |
| 4 | $(5,4,2)$ | 222 | 168 | 18 |
| 4 | $(5,4,1)$ | 29 | 26 | 19 |

At 1,000,003 the test forms the nullspace first. At 1,000,033 it eliminates the evaluation coordinates in the augmented product matrix in the other order. The ranks again reach 2 and 19. Thus all input relations are reductions of regular relations by [the lower-level argument](SATURATION.md#which-relations-can-add-a-direction). Neither extra class is absorbed.

The $SU(3)$ seven-letter contributions in [the diagram expansion](receipt.txt) total
$$
64+171+84+66+42+3+1=431.
$$
R-007 adds ten, for $431+10=441$. The $SU(4)$ highest multiplicity gives $1\cdot6=6$.
