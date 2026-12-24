# Counting the shear and translation images

[Examples](README.md) · [Independence after both total derivatives](QUOTIENT.md) · [Exact characters](characters.py)

## The compact input

For a positive excitation $m$ put $b=6+2m$. With $k$ scalar spectators the undotted source has highest counts $(k+b+2,b,b)$, length $Y=k+11+2m$ and level $40+12m+2k$. Use the following sufficient lower bounds $\kappa$ on $k$ from the [three-colour endpoint](../su3_residue_20261224/README.md) and the [two-orbit transfer](../collision_multiplets_20261224/ORIGIN.md).

| Gauge group | $\kappa$ | Allowed $k\ge\kappa$ | Number of wall types |
|---|---|---|---:|
| $SU(3)$ | $10+4(m-1)$ | all integers | 1 |
| $SO(5)$ or $Sp(2)$ | $20+6(m-1)$ | even | 2 |
| $G_2$ | $36+10(m-1)$ | even | 2 |

Write $F$ for the flavour triplet. At $k=\kappa,\kappa+1$ in the allowed range use the common direction, with compact flavour representation $\operatorname{Sym}^{k+2}F$ times the $b$th determinant power. At $k\ge\kappa+2$ use the [independent spectator products](../collision_multiplets_20261224/FLAVOUR.md#independent-spectator-flavours) with representation $\operatorname{Sym}^2F\otimes\operatorname{Sym}^k F$ and the same determinant power. One may take a compact equivariant section onto the retained coefficients at each degree and each wall type. These compact representations therefore occur on actual undotted first survivors. The second image is injective on them by the published block pairing, including on their triple translates.

The irreducible tops have rows $(b+k+2-i,b+i,b)$ with $i=0$ in the common case and $i=0,1,2$ in the separated case by the horizontal Pieri rule. The dimension per orbit before translations and shears is
$$
 N_{m,k}=
 \begin{cases}
 \binom{k+4}{2}&k<\kappa+2,\\
 6\binom{k+2}{2}&k\ge\kappa+2 .
 \end{cases}
$$

## Adding the weights

Take $s$ forward shear operations, then $r$ distinct odd translations. Each shear removes one unit of a flavour and adds one dot, so the total Taylor degree $d$ stays fixed. Each translation increases $d$ by one. The resulting source has
$$
 d=20+6m+k+r,\quad Y=11+2m+k,\quad
 d-Y=9+4m+r,\quad j=2d+s.
$$
The output has $d-2,Y-1$ and two additional dots of each sign. At fixed source degree and length the difference $d-Y$ determines $m$ and $r$ since $0\le r\le3$. Thus $Y$ fixes $k$ and $j$ fixes $s$. Different total degrees and lengths remain distinct in the derivative quotient since both total derivatives are homogeneous. The [full translation proof](QUOTIENT.md) gives independent images for all remaining choices.

Each orbit and allowed $(m,k)$ therefore contributes the following coefficientwise lower bound with $x$ marking level:
$$
 N_{m,k}\,x^{40+12m+2k}(1+x)^6(1+x^2)^3 .
$$
Including all the allowed inputs gives the counts below. Entries are ranks **at the indicated level** summed over weights and lengths, including all right spins and after dividing out both total derivatives.

| Theory | Starting level | First seven consecutive ranks at least |
|---|---:|---|
| $SU(3)$ | 72 | 91, 546, 1743, 4088, 8169, 14910, 25445 |
| $SO(5)$ or $Sp(2)$ | 92 | 552, 3312, 9936, 20976, 38088, 66240, 110400 |
| $G_2$ | 124 | 1560, 9360, 28080, 59280, 107640, 187200, 312000 |

For example $1743=91(15+3)+105$ includes $1365$ with two shears, $273$ with one translation and $105$ from $k=11$. Only the first two groups occur in the polynomial from $k=10$ alone.

## One weight with dots of both signs

For a fixed flavour output of the operations on the **source**, add back the two removed indices and subtract the indices of the odd translations. In the common family one compact component is available for every such triple with all entries at least $b$. In the separated family six are available if all entries are at least $b+2$, since every graviton pair then fits.

At dots $(1,1)$ there are $3\cdot3=9$ shear choices. At $(2,0)$ only $\binom32=3$ are possible. The difference $9-3=6$ counts singlets wherever all nine weight choices fit with fixed compact multiplicity. This subtraction removes the weight-zero component of every spin-one copy. There is no higher spin at total dot count two in the source. Both shears of a repeated flavour give an alternating pair in the two dot labels. Different flavours give one alternating and one symmetric pair. The page map respects these spin labels.

For the first excitation in three colours the single-weight calculations are

| $j$ | $k,r$ | Final flavour counts of source | Compact multiplicity per choice | Rank on the span | Singlets |
|---:|---|---|---:|---:|---:|
| 74 | $10,0$ | $(12,11,11)$ | 1 | $9$ | $6$ |
| 78 | $12,0$ | $(12,12,12)$ | 6 | $54$ | $36$ |
| 80 | $12,1$ | $(13,12,12)$ | 6 | $3\cdot6\cdot9=162$ | $108$ |
| 84 | $13,2$ | $(13,13,13)$ | 6 | $3\cdot6\cdot9=162$ | $108$ |

At 94 in $SO(5)$ or $Sp(2)$ take $k=20,r=0$ for $(15,15,14)$. At 126 in $G_2$ use $k=36,r=0$ for $(20,20,20)$. Each compact weight occurs once per orbit. In each theory this gives $2\cdot9=18$ images including $2\cdot6=12$ singlets. Here $Sp(2)=USp(4)$ and the two level-94 gauge algebras are isomorphic. The two independent wall types occur **within each** theory.

## Independent checks

[The character script](characters.py) first enumerates the compact scalar monomials and nine binary choices directly. In the other calculation it starts at each transposed Taylor diagram of the full source and independently at its shifted target. It adds a vertical strip for all translations of any one order. To recover weights it removes two vertical strips for the two dots and three horizontal strips for flavours. At translation order $r$ remove the two total derivative images from order $r-1$ and restore their intersection from order $r-2$. This is inclusion-exclusion in the free translated module proved in [the quotient argument](QUOTIENT.md#adding-three-odd-translations). The answer at order four is zero. The checks compare every weight at orders zero to three for $(b,k)=(8,10),(8,12),(10,14)$, with separated flavours in the middle test.

The level check counts by $(m,k,r,s)$ and independently reconstructs these values from the length, dots and level over 81 consecutive levels per group. The character counts concern the stated family, with no assumption of completeness of the surrounding cohomology.
