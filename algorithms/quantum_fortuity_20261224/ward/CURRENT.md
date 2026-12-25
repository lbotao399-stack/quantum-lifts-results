# How much of the physical current is needed?

[Physical argument](PHYSICAL.md) · [Exact colour tests](current.py) · [Matrix derivative](../massey/ANOMALY.md#matrix-derivative) · [Related gauge-theory argument](../../n4_current_20261221/PAIR.md)

Use the physical supersymmetry and gauge Ward identities on the full singlet quotient. Assume a massless homogeneous local normal-product frame with the ordinary weak Wick expansion, covariant Taylor letters, local forest subtraction and no further finite mixing. Use the [geometric letter dictionary](../CUBIC.md#the-operator) and the symmetry-preserving sum-of-cubes branch, with nonzero leading cubic. We require the tree charge and a **nonzero Konishi residue** in this frame. Only their ratio in the same coordinates matters below. No numerical coefficient from a maximally supersymmetric theory is used.

Write $D_0,D_1$ for the rational split and ordered triangle. Remove the leading coupling from the physical charge as in the [weak comparison](../../su3_primary_20261220/WARD.md#the-finite-mixing-equations). Write $c_0D_0$ for its constant term and $c_1$ for its first coefficient on $\operatorname{Tr}(AX)$ divided by $4N\operatorname{Tr}(L_-L_+)$. The factor $i$ per dual is understood. The common nonzero constants can depend on the colour number $N$. We show that the first coefficient on the source rows in question is $c_1D_1$. At the second power only the part changing both dotted counts by two could enter the obstruction considered here, and it vanishes on these inputs.

## Counting active letters

Let $\Theta$ count scalar slots, with $1,2,3,0$ on a scalar, dual fermion, gauge antifield and differentiated ghost respectively. Let $n_+,n_-$ count dotted derivatives, $Y$ count letters and $j=2(E+J_L)$ be the level. The identities
$$
 j=2\Theta+3(n_++n_-),\qquad 2J_L=\Theta+n_++n_--Y
$$
imply, for the supercharge at common dotted shift $s$ and with $r,t$ active inputs and outputs,
$$
 \delta\Theta=-3s,\qquad r-t=s-1.
$$
Here $r$ is a letter count. At power $m$ of the undivided charge a connected current graph has
$$
 r+t\le m+2,\qquad r+t\equiv m\pmod 2 .
$$
The current and cubic and quartic interactions have at most two legs plus their power. Every connecting edge consumes two. Extra powers from the weak conformal tuning come in pairs in the canonical frame. Covariant-jet and field-equation substitutions obey the same bound. Shrinking a subdivergence keeps its external legs. The [local connected expansion](../../g2_current_20261220/CURRENT.md#connected-terms) applies with the extra cubic matter tensor and its quartic potential. A disjoint normal-product component has $r-t=s$. At power one it would require a single incoming leg losing dots or a single outgoing leg gaining dots, both forbidden by dotted spin. At power two it preserves length. It cannot affect the two maximal shifts. These statements use the stated frame and locality hypotheses.

For $s>0$ a single output has too high a spin, and for $s<0$ a single input does. Vacuum channels are excluded. This leaves

| $m$ | $(r,t,s)$ |
|---|---|
| 1 | $(1,2,0)$ |
| 2 | $(2,2,1)$ |
| 3 | $(1,2,0),(2,3,0),(3,2,2)$ |

The size of a letter is its scalar slots plus dots. Each size is at least one. At $2J_L=2$ the total size exceeds the letter count by two. Thus **every three letters have at most five slots**. Six are required for $s=2$. Likewise each active pair has size at most four. For $2J_L=1$ the bound on a pair is three.

## Fixing the first coefficient

For $s=1$ both outputs must have a dot since a single dotted output carrying all dots would have spin greater than the sum on the inputs. The perturbative individual cube-root phases and dotted spin give the following complete list, up to flavour permutations and magnetic weights. Use $F$ here for the gauge antifield, $L_\pm=\partial_{+\dot\pm}c$ and $L_{pq}=\partial_+^p\partial_-^q c/(p!q!)$ for the divided ghost jets. In this table $\partial$ is a holomorphic derivative.

| Input | Output type |
|---|---|
| $X,A$ | $L L$ |
| $F,X$ or $A,A$ | $L\,\partial X$ |
| $\partial A,X$ or $A,\partial X$ or $F,L$ | $L L_{(2)}$ |

Here $L_{(2)}$ has two dots. For example a pair of different duals has phase $(-1,-1,0)$ up to permutation, so it cannot leave a single scalar. The individual phases are used only for weak coefficients.

For the first, second with $F$, and last rows the external letters include a gauge field and transpose selects even colour parity. At four legs the connected term is a tree. A gauge vertex uses a commutator. Two symmetric matter cubics have no external gauge leg, and a single symmetric tensor with a commutator is transpose-odd. The same classification holds for a quartic vertex by expanding its two tensors. The possible even tensors on input test colours $x,y$ and output colours $u,v$ therefore have the two entries
$$
 \left(\operatorname{Tr}([x,u][y,v]),\
       \operatorname{Tr}([y,u][x,v])\right)
$$
by Jacobi. In the size-three row the singlet of two odd dotted letters is colour-symmetric. Only the sum can occur. The ordered tensor on $\operatorname{Tr}(AX)$ gives $4N\operatorname{Tr}(L_-L_+)$ by the [adjoint trace](../massey/ANOMALY.md#matrix-derivative). This fixes the open tensor.

For $A,A$ the change of transpose sign requires an odd colour tensor antisymmetric in $x,y$. Invariant quartics are spanned by defining traces and products of two traces. The products are transpose-even. Antisymmetrizing the cyclic words and taking negative transpose gives the two entries
$$
 \left(\operatorname{Tr}([x,y]\,(uv+vu)),\
       \operatorname{Tr}(xuyv-yuxv)\right).
$$

Subtract $c_1D_1$ from the physical first coefficient. Its anticommutator with $D_0$ vanishes on the seven singlet probes below by nilpotence. For the ordered coefficient this is also checked directly at parameters $4,5,8$ in universal words. The weighted split is constant and the triangle affine in $N^{-2}$, so the word checks suffice for all $N$. A split preserves total size and adds one letter. On every probe the resulting active pair has size at most three and the difference is already zero there. Hence the output of the difference has **zero split**.

## Why a zero split forces zero coefficients

Call the even and odd two-entry rows just displayed $E(x,y,u,v)$ and $O(x,y,u,v)$ for the colour tests in this section. Use traceless matrices for every argument. Products in the probes denote separate defining traces where there is a space.

1. Test `XF`, `XF YY` and `XF XYZ` minus `XF XZY`. Subtract the identity for `XF` times the second factor to keep just cross terms. Use $\operatorname{Tr}(Y^2)/2$ in the first cross term. Write $s,t,r$ for the scalar values of $X,Y,Z$ and $z,w$ for the two ghost test colours. The two choices give, before adding the term interchanging $z,w$,
   $$
   \begin{aligned}
    &E(s,t,z,[w,t]),\\
    &E(s,[t,r],z,[w,s])+E(s,[r,s],z,[w,t])+E(s,[s,t],z,[w,r]).
   \end{aligned}
   $$
   The plus sign is from the spin singlet and odd ghosts. This fixes the $F,X$ pair, allowing arbitrary scalar spectators by flavour symmetry.
2. Test `AY AZ`. The two input colours are the values of $Y,Z$. The bare $X$ in the split can be assigned an independent value $w$. For the two ghost colours $u,v$ the row is
   $$
    O(x,y,u,[v,w])+O(x,y,v,[u,w]).
   $$
3. Test `A+Y XX`, `AY X+Z` and `FY L+Z` separately. A plus on a letter means its plus derivative. Each unknown pair is isolated since the $F$ with a scalar was fixed first. The other trace in the first test supplies $X$ twice. The two input colours can vary independently in all three tests. The highest doublet on the output uses $L_+L_{11}-2L_-L_{20}$. Polarize the two plus ghosts by $u,v$ and the minus ghost by $w$. The alternating sign from exchanging the plus ghosts and the divided-jet coefficient give
   $$
    E(x,y,u,[v,w])-E(x,y,v,[u,w])-2E(x,y,w,[u,v]).
   $$

For an explicit test let $e_{ij}$ be the elementary matrix with entry one at row $i$, column $j$. In the first three colours the matrices indexed from 0 through 7 in order are
$$
 e_{12},e_{13},e_{21},e_{23},e_{31},e_{32},e_{11}-e_{22},e_{22}-e_{33}.
$$
The first row of the scalar test uses the cubic spectator and the second uses the quadratic. The ordered arguments there are $(s,t,r,z,w)$. In the other tests they are $(x,y,u,v,w)$.

| Test | First tuple | Second tuple | Rows | Determinant |
|---|---|---|---|---:|
| Scalar | $(0,1,2,2,4)$ | $(0,2,0,0,6)$ | $(-1,1),(-4,0)$ | 4 |
| Two duals | $(0,1,2,2,5)$ | $(0,2,0,3,4)$ | $(0,-2),(1,0)$ | 2 |
| Three ghosts | $(0,0,2,3,4)$ | $(0,2,0,3,4)$ | $(2,2),(1,-2)$ | $-6$ |

All three minors are nonzero in every $SU(N)$ under consideration. This determines the relevant first action on arbitrary colours using only singlet Ward identities. It leaves the order-two shift-zero action undetermined.
