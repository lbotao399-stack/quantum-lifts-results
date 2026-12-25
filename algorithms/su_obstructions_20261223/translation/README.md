# The four-colour second target modulo translation

[First candidates](../TEST.md) · [Reconstruction](verify.py) · [Diagonal calculation](quotient.inc) · [Run record](receipt.txt)

In the ordered relative $SU(4)$ complex at $j=36$, charge conjugation $+1$, consider the [page shifts](../../su3_window_20261221/level36/PARTNERS.md) from the undotted compact top. Write $A=1,B=2,\ldots$ for the [transposed Taylor rows](../../su_windows_20261220/PROOF.md) and use a subscript for the letter count. With dotted slots before flavours, the three tops are
$$
\begin{array}{c|c}
\mathrm{JDD}_{13}&(0,0;10,4,4)\\
\mathrm{ICCB}_{13}&(1,1;9,3,3)\\
\mathrm{HBBBB}_{12}&(2,2;8,2,2).
\end{array}
$$
The induced second differential from every first-page survivor in the first row is zero. The proof establishes injectivity of restriction **after quotienting by translations in the first flavour**. It makes no assumption of injectivity on the entire last row.

## Signed ranks

Use the [folded colour frames](../../su4_window_20261221/level30/RANKS.md#exact-signed-ranks) with all subdiagrams in the four computations, at both $251$ and $239$. The primes exceed four times the maximum Taylor degree. Minors of the incoming and outgoing classical splits give the following upper bounds over the rationals.

| Diagram | Letters | Cochains | Incoming | Outgoing | Upper bound |
|---|---:|---:|---:|---:|---:|
| FBBBB | 12 | 12,653 | 9,860 | 2,792 | 1 |
| GBBBB | 12 | 57,176 | 37,381 | 19,732 | 63 |
| HBBBB | 12 | 143,558 | 76,053 | 67,173 | 332 |
| IDD | 13 | 94,636 | 44,487 | 50,149 | 0 |

For GBBBB the full positive signed Euler characteristic with even lengths positive is $381$. At all odd lengths the bound is zero. At even lengths only $8,10,12$ can contribute. At the terminal length fifteen use the [commuting scalar quotient](../../su_windows_20261220/PROOF.md#terminal-scalar-quotient), zero since there are five rows. The dimension at twelve is at least
$$
381-67-251=63 .
$$
Thus it is exactly $63$.

## The kernel of the first append

Write $T_1$ for the first flavour append and $L_1$ for its Taylor lowering. On compact tops, $T_1$ adds a box in the first row. Its square vanishes. The kernel at GBBBB comes entirely from FBBBB.

Here are details of this last assertion. Work first with ordinary auxiliary labels in the transposed Schur calculation. Use the [exterior strip decomposition](../../su_quantum_20261221/SATURATION.md#which-relations-can-add-a-direction) on the classical spaces. On any given copy take the longest nonzero strings of lowerings. They land in joint lowest spaces. The [positive lowering composite](../../su_windows_20261220/PROOF.md#taylor-lowering) permits subtraction of the corresponding translates. Repeating with shorter strings gives a direct sum of exterior strips from lowest copies. A string of anticommuting lowerings removes at most one box per row. Thus all possible lowest ancestors of GBBBB are nonrows, including those obtained by removing from each of rows two to five.

In the tensor product of an exterior power with the representation of a lowest ancestor, a highest vector has a nonzero term on the highest line of that ancestor. Indeed take a maximal weight of the second factor present in the vector. Raising that factor could only be cancelled from a strictly higher such weight. Hence it is killed by each simple raising operator. The accompanying exterior monomial uses precisely the rows of the strip. If row one is absent, wedging the first label gives a nonzero term and the result is still highest. If row one is present, remove it from the strip. The remaining diagram FBBBB is dominant. Wedging the first label now gives a nonzero GBBBB vector in that same summand, unique by the exterior Pieri rule. This proves the kernel assertion on multiplicity spaces. The same first-row map holds on the compact tops with two odd dotted labels. The first row is the even first flavour in the transposed model, and the highest tensor for the extra box is the first label times the old highest tensor. All three diagrams satisfy the hook bound.

It follows that the rank from GBBBB to HBBBB is at least $63-1=62$. Thus the dimension of the HBBBB quotient by this image is at most $332-62=270$.

## Independent lower bound

Restrict to diagonal jets. Use the full Weyl-invariant tensor spaces of [the four-colour construction](../../su4_window_20261221/level30/RANKS.md) at length twelve. They include tensors outside the span of scalar products and their translates. The two primes give the same minor ranks.

| Target | Preceding diagonal dimension | Target diagonal dimension | Protected columns, rank | Append on all tensors, rank | Append on protected columns, rank | Joint rank of target products and all appends |
|---|---:|---:|---:|---:|---:|---:|
| GBBBB | 1 | 122 | 62 | 1 | 1 | 62 |
| HBBBB | 122 | 975 | 331 | 121 | 61 | 391 |

The nonzero first append from the one-dimensional FBBBB diagonal gives a kernel at the next step. Hence $121=122-1$ is also a rational upper bound on that next rank. The joint minor therefore supplies at least
$$
391-121=270
$$
independent restrictions modulo **all** diagonal appends. Diagonal restriction annihilates classical boundaries and commutes with translation. Thus both quotient bounds are attained. In particular HBBBB has exactly $332$ copies, the append has rank $62$, and restriction on the quotient is injective. The diagonal minor of rank $331$ alone would not give this conclusion.

## The second page

For a surviving top $[O_0]$, let $O_1$ solve $Q_0O_1=-Q_1O_0$ with all intermediate diagrams retained. The [ordered Ward identities](../../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map) give
$$
d_2[O_0]=[Q_2O_0+Q_1O_1].
$$
The page map lands in the indicated Taylor multiplicity. A change by any classical cycle in $O_1$ contributes a first image. By the [Cartan image theorem](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md), first images and the second image restrict to zero. Thus a classical representative of the second image in HBBBB is $T_1$ of a GBBBB class. The GBBBB top has third row two and admits no outgoing first shift. In particular $T_1 d_2[O_0]=0$ on the second page.

Lowering the source gives only IDD and JDC at thirteen letters. The first has zero positive cohomology and the second has third row three, which forbids a second shift. The [lowering Ward identity](../../su_quantum_20261221/SATURATION.md#lowering-on-the-ordered-kernels) gives $L_1 d_2[O_0]=0$. The target has Taylor degree sixteen and first flavour count eight. The anticommutator now gives
$$
8d_2[O_0]=(16-8)d_2[O_0]=(L_1T_1+T_1L_1)d_2[O_0]=0.
$$
This argument is independent of the size of the incoming first image and of the choice of correction. It does not decide whether the JDD source survives the first map.

## Reproduce

From the repository root with the [rank dependencies](../../su4_window_20261221/level30/README.md) and assertions enabled, run

~~~sh
python3 -Bu algorithms/su_obstructions_20261223/translation/verify.py --prime 251
python3 -Bu algorithms/su_obstructions_20261223/translation/verify.py --prime 239
~~~

Either run also rebuilds the diagonal test at both primes. For only that test add `--cartan-only`.
