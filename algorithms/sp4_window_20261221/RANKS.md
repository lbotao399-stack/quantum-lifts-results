# Five kernels at length twelve

[Window](README.md) · [Changes to the endpoint computation](rank4.patch) · [Entry point](run.py) · [Checks](receipt.txt)

## From endpoint identities to Taylor types

Use the [symplectic resolution](../sp3_window_20261221/RESOLUTION.md) and [join calculation](../sp3_window_20261221/RANKS.md) with the following bounds. In the sign twist the lost endpoint types are even rows with first row at least ten. At $Y\le15$, take the one-pair quotient $F_5^p$ with counts of edges, even and odd ends
$$
(Y-5-p,10+p,p).
$$
In the line calculation for $n\ge5$, $\lambda_1\ge2n+2$ leaves $\lambda_2\le2(Y-n)-(2n+2)\le8$. At most one shifted interchange is possible. The excess cohomology has the first two rows odd, the second at least eleven and all remaining rows even.

Use the two-pair quotient $G^p$ with counts $(Y-11-p,22+p,p)$. At auxiliary degree $q$ the bound $p+q\le4$ gives the positive Laplacian bound $q(11-p)$ for $q>0$. The quotient weights are $(11+2q-2i,11+2i)$ with $0\le2i\le q$. The leftover symmetric-edge weight has first row at most $2(Y-11-q)\le8$. Thus the two-pair calculation gives exactly the required two odd rows in degree zero.

For the substitution $B$ of an odd end by $y$, the opening $A$ of an edge by $yy^{\mathsf T}$ and the invariant projection $\pi$, use
$$
T=\pi B A^5/5!.
$$
The two derivative identities in the [anticommutator](../sp3_window_20261221/RESOLUTION.md#the-map-between-them) both have coefficient six in place of five. On the 34 highest weights the outgoing rank bounds $0,1,2,3$ occur $20,8,4,2$ times. Appending the determinant pairing of the two eleventh powers raises every bound by one at both primes. This proves the isomorphism on the unwanted cohomology. The total resolution puts $G^p$ in degree $p+2$.

Independently fold signed weights at the Weyl vector $(4,3,2,1)$, with the 32 roots of $C_4$ and four copies of zero. The finite multiplicities agree with the stable ones minus the lost endpoint diagrams at every cycle type. The 492,485 identity coordinates give 9,213 after joining, counted in diagram multiplicities. The open path counts are $5+p,11+p$. At closed excess $q$ the original lengths are $d-p-q,d-2-p-q$, respectively.

## Remaining ranks

The full anticommutator vanishes on 25,672 entries in 60 shapes. Before adjoining positive closed hooks the two cohomologies have dimensions 1,744 and 127. The cross rank 119 leaves 1,625 and 8. In each summand cancel the pairs with unit minors over the rationals localized at 251, then cancel the cross pairs. All remaining lengths are even, so no preserving or later differential can remain. The second prime reorders the path bases and checks the transpose ranks.

| $Y$ | Closed excess 0 | 1 | 2 | 3 |
|---:|---:|---:|---:|---:|
| 10 | 101 | 0 | 0 | 0 |
| 12 | 646 | 476 | 176 | 12 |
| 14 | 886 | 478 | 0 | 0 |

For the restriction $H(C)^*\to H(I)^*$ start with the scalar part. Distinct assignments to at most four planes are independent. Five nonempty even blocks give a [Pfaffian identity](../so_sp_product_map_20261221/THREE.md#nine-directions-and-a-tenth-test), and multiplication followed by collision subtraction gives every larger distinct assignment. The difference between stable and remaining scalar multiplicities is exactly the ideal dimension at each diagram.

Apply [one exterior-pair substitution](../sp3_window_20261221/RANKS.md#rank-in-the-stable-complex) inductively to these restrictions and their zero-hook descendants. The rank on the one-hook projection is $476+478=954$, the entire allowed bound. On its kernel the zero-hook rank beyond scalars is 1,355. The stored operations give the four counts at each diagram and open excess. For closed excess two and three take the product with a positive quadratic hook before marking. Terms marking that hook have lower excess. This gives all $176+12$ remaining positive coordinates.

The two-pair part starts at degree fourteen on $HCC,HDAA$. Test the full compact weights with the [signed five-path calculation](../sp4_product_20261221/RANKS.md) using 840 split rows. The determinants include all finite identities and the incoming split ranks.

| Dotted-first weight | Diagrams | $\dim I^{12}$ | Outgoing | With commuting coefficients | $\dim H^{12}(I)$ |
|---|---|---:|---:|---:|---:|
| $(0,0;8,3,3)$ | HCC | 311 | 184 | 195 | 11 |
| $(2,0;8,4,0)$ | IE, IDA, HEA, HDAA | 1,007 | 641 | 694 | 53 |

The joint minors exceed the outgoing ranks by the whole last column, proving injectivity. The two-pair subspace on the dual side is the quotient by the cross image and is preserved by slot substitutions. Its even part has no lower degree. The [translation and lowering identity](../so11_window_20261220/RANKS.md#saturation-by-actual-cycles) gives all six admissible one-box extensions from the two initial copies. All eight two-pair directions are therefore reached.

## The opposite bound

Five possible missing directions remain after the projection tests. At $EBBBB$ the domain of dimension five maps to a space of dimension four. At $GBBB$ the corresponding dimensions are six and thirteen. Here counting alone does not work. The [independent compact kernel](../sp4_product_20261221/RANKS.md) has
$$
589-355-189=45,\qquad 233-189=44 .
$$
The parent pairing gives an actual nonzero connecting class. The only possible defect at that weight is $GBBB$. Its three allowed first translations are independent by the nonrow lowering identity, since there is no kernel in the preceding degree. This proves the five deficits from both sides.

At even length subtract the proved restriction rank from the stable dimension. At odd length take the kernel one step higher. The ideal starts at ten letters, so the unit and the connected hooks of lengths two, four, six and eight survive independently. The degree-eight characteristic polynomial and its translations express all higher connected hooks as products. Every odd proper product would require an odd class below eleven. The two derivative quotients use [both translations and their intersection](../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections).
