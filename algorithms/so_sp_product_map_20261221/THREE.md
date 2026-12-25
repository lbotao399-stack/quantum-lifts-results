# The nine common relations at rank three

[Product map](README.md) · [Full $SO(7)$ calculation](../so7_window_20261221/README.md) · [Compact checks](three.py) · [Polynomial tests](relations.py)

## All three neighbouring spaces

At level 24 keep the singlet of dotted spin and the flavour highest weight with conserved charges $R_i+J_L$ equal to $(6,3,3)$. With common dotted degree $s$ the flavour counts are $(6-s,3-s,3-s)$ and the length is $12-s-2J_L$. Each entry below is the classical multiplicity before the first differential. The incoming, tested and outgoing spaces occur in that order.

| $s$ | $SO(7)$, $2J_L=3$ | $2$ | $1$ | $Sp(3)$, $2J_L=3$ | $2$ | $1$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 21 | 0 | 0 | 20 | 0 |
| 1 | 149 | 0 | 33 | 149 | 1 | 33 |
| 2 | 0 | 130 | 0 | 0 | 129 | 0 |
| 3 | 16 | 0 | 7 | 16 | 0 | 6 |
| Total | 165 | 151 | 40 | 165 | 150 | 39 |

For the orthogonal side [three.py](three.py) multiplies the [native rows](../so7_window_20261221/data/so7.csv.gz) by both compact Weyl denominators and independently removes the Taylor strips from the [diagrams](../so7_window_20261221/data/so7.json.gz). The only class outside the stable image in these spaces is at $s=2$, length eight and transposed Taylor type $(4,3,3)$.

Use $I$ for the ideal of symplectic identities in the stable trace complex $C$. For each flavour-first weight the columns below start at length eight and end at its Taylor degree. The last column is the rank of $H(I)\to H(C)$.

| Weight | $\dim I$ | Split ranks | $\dim H(I)$ | Rank in $H(C)$ |
|---|---|---|---|---|
| $(6,3,3;0,0)$ | 16,119,263,191,41 | 16,103,150,41,0 | 0,0,10,0,0 | 0,0,10,0,0 |
| $(5,2,2;1,1)$ | 157,466,495,149 | 156,310,149,0 | 1,0,36,0 | 1,0,35,0 |
| $(4,1,1;2,2)$ | 97,142,55 | 90,52,0 | 7,0,3 | 7,0,3 |
| $(3,0,0;3,3)$ | 4,1 | 1,0 | 3,0 | 3,0 |
| $(6,3,2;0,0)$ | 16,58,75,25 | 16,42,25,0 | 0,0,8,0 | 0,0,8,0 |
| $(5,2,1;1,1)$ | 64,102,52 | 58,44,0 | 6,0,8 | 6,0,8 |

The first counts use the [paired endpoints and skew characters](../sp_product_family_20261221/DELETION.md#why-the-dimensions-stabilize) at rank three, with no large-rank substitution. To reproduce the minors take four open paths, close all eight ends by the 105 signed matchings and split every jet by the [native rule](../sp4_product_20261221/tape.cpp). Apply the [highest projection](../sp4_product_20261221/endpoints.py). At each length the displayed lower bounds on the split exhaust an adjacent space with the preceding or following rank. Appending commuting coefficients in each trace gives the joint ranks in the [receipt](receipt.txt). For example at the second weight and length ten,
$$
495-310-149=36,\qquad 184-149=35.
$$
The [audited nonzero primitive](../quantum_ring_strict_audit_20261204/CERTIFICATE_AUDIT.md) gives a kernel direction here, so 35 is sharp. All other joint tests attain the full cohomology. The integer tests on the raw words and the compact projections followed by reduction modulo $1000003$ give lower bounds over the rationals. Character dimensions and $Q_0^2=0$ supply the complementary bounds.

For the middle space the undotted and four-dot stable dimensions are respectively 30 and 136. Evaluating on three arbitrary Cartan planes gives ranks 20 and 129. The two outgoing stable spaces before evaluation have dimensions 68 and 9. The same diagonal test gives 33 and 6. The one-translation space at $(6,3,2;0,0)_{10}$ has dimensions 17 and 9. Every test uses polarized rows and translated symmetric traces through degree six. The diagonal images in these five tests attain the symplectic upper bounds.

## The surviving first image and the vanished multiple

The [first orthogonal current](../orthogonal_current_20261220/PAIR.md#current-residue) at $(3,3,3)$, length eight, has multiplier
$$
(7-9+1)\,3(3+1)(3+2)=-60 .
$$
Its image in type $(2,2,2,2)$ is nonzero by the [full harmonic test](../so7_recombination_20261204/README.md). The [translation with lowering](../su_windows_20261220/PROOF.md#taylor-lowering) along the first row has target composite $8-2=6$. Thus the translated map from $(4,3,3)$ to $(3,2,2,2)$ is nonzero. The [two odd substitution identities](../n4_d2_20261219/WARD.md) extend this map to the irreducible covariant modules with the determinant shift. Removing the vertical dotted strips gives the tested component once at $s=2$ and its image once at $s=3$. The other 150 middle directions and all incoming directions are stable. The outgoing rank is one.

Here multiplication first by $\operatorname{Tr}(X^2)$, $X$ the first scalar, behaves differently from [rank four](../sp4_product_20261221/CURRENT.md). In the terminal type $(4,2,2,2)$ the two stable copies have zero finite image. There is a direct two-column check. Take the first two identity columns of the [orthogonal pencil](../sp4_product_20261221/CURRENT.md#multiplication-before-translation) with one power of $G_{11}$ instead of two, and the tested quadratic multiple with no $G_{11}$. The two tests on length partitions $(2,2,2,2,2)$ and $(4,2,2,2)$ give
$$
\begin{pmatrix}
-27/4&-27/2&27/10\\
225/4&135&-3/2
\end{pmatrix},
\qquad
\det_{\text{first two columns}}=-1215/8 .
$$
The first two Pfaffian degrees are eight and nine, both greater than seven. The third column equals $-34/15$ times the first plus $14/15$ times the second. Multiplication gives zero before the subsequent translation.

## Passing from an identity to a product

Write $\mathbf Q=Q_0+\hbar Q_1+\cdots$. Use the stable identities and marked action at the given loop value as in the [polynomial specialization proof](../sp4_product_20261221/PRODUCT.md#a-functional-on-the-eleven-relations). If $P$ is a closed marked product combination with leading classical relation, lift that relation to
$$
P_0=A+Q_0K,\qquad A\in I,\qquad Q_0 A=0 .
$$
Then $Q_0(P_1-Q_1K)=-Q_1A$. The first remainder in the finite quotient maps to $-[Q_1A]$ by the connecting map. In the rank-three undotted problem its destination has length nine, with no stable cohomology. Thus it vanishes if $Q_1A$ is an ideal boundary.

A simultaneous flavour translation anticommutes with $Q_0$ and $Q_1$ on invariant words. For the pair, the exterior kernel is the product of the three coordinate differences, unchanged by simultaneous translation. Both affine output arguments shift by exactly the same odd parameter. Moving its coefficient past the odd action gives the sign. This can first be checked with the constant ghost included and then restricted to invariant positive jets. This calculation concerns translations, distinct from the two odd substitutions changing flavours into dots.

If $Q_1A$ is an ideal boundary, so is its translated counterpart. This property persists upon multiplication by a stable cycle with a closed completion. Indeed the order-one [marked Leibniz identity](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L2996-L3011) gives the ordinary product of the two variations modulo the split of the first marked contact. The contact on an identity and a second factor lies in the ideal by finite evaluation, and the variation of the second factor is a stable boundary. The same statement holds after compact projection.

## Nine directions and a tenth test

For four or five scalar traces take the sum over distinct occupied planes with the original trace factors of two. Its recursion multiplies by the first trace, then subtracts twice each merger of that trace into one other trace. This is [orbit in the product code](../sp4_product_20261221/products.py). The expression vanishes on three planes. On the orthogonal side [relations.py](relations.py) finds equality of the stable finite dimension and diagonal rank at all 19 scalar weights used. Thus every such polynomial is an orthogonal relation.

On the symplectic side use the [self-adjoint path Pfaffian](../transfer_20261212/SP.md#5-complete-primitive-exclusions) on the symmetrized even words of those traces. The ordered cycle coefficient on $k$ paths for permutation $\pi$ is $\operatorname{sgn}(\pi)2^{k-\#\mathrm{cycles}(\pi)}$. Ordering inside every trace gives precisely the distinct-plane recursion. Every ordering difference is a split boundary. This scalar ideal lift has zero $Q_1$ since two singles cannot supply three flavours. Translate twice, or distribute the two translations between a four-trace identity and a quadratic spectator. The preceding calculation kills every first remainder. The resulting rank at $(6,3,3;0,0)_{10}$ is eight.

For the last relation use the full eight-dimensional kernel at $(6,3,2;0,0)_{10}$. Both finite images have rank nine there and are detected on the diagonal. At the shifted weight $(5,2,1;1,1)_{10}$ all eight classes of $H(I)$ inject into $H(C)$ by the last row of the identity table. Therefore $Q_1$ of any closed identity at the preceding weight is an ideal boundary, since every stable class has closed completion. Translate in the third flavour and project to highest weight. This adds one independent column. The resulting nine relations exhaust the orthogonal kernel $30-21=9$ and have zero first remainder on the symplectic side.

Read the commuting coefficients $u,v,w$ by prefixing each of the following by two copies of the trace `11`. The three singleton flavour codes are $1,2,4$, addition denotes exterior union of disjoint subsets, and spaces separate traces.

~~~text
22 25 45
16 22 45
11 26 46
~~~

Every one of the nine columns has $6u-3v+w=0$. On the [audited product](../quantum_ring_strict_audit_20261204/README.md) the 1,212 ordered terms give 578 commuting terms with
$$
(u,v,w)=(143/60,143/60,17/20),\qquad 6u-3v+w=8 .
$$
It vanishes on three planes and has 370 nonzero orbit coefficients on four. Its audited relative coefficient is $-112$ on the fixed lower reference $\omega_{\rm low}$. Consequently the tenth direction is nonzero in $SO(7)$, and for **every** undotted classical relation on the symplectic side the first remainder is
$$
[P_1-Q_1K]=-14(6u-3v+w)[\omega_{\rm low}] .
$$
There are no incoming lifts from the 165 stable sources. The missing symplectic direction is completed by dividing the audited product once, with the [full 129-dimensional homogeneous freedom](../quantum_completion_freedom_20261204/J24_REVIEW.md). The two ranks therefore give the same 150 formal survivors per component.
