# The one nontrivial finite gauging that still tests the product line

[Question](../../FINITE_LINE_TEST.md) · [Local projection](../README.md) · [Parent isomorphism](../../mixed/orthogonal/README.md) · [Orders](ORDERS.md) · [Three maps](checks.txt)

At $SO(9)$ and $Sp(4)=USp(8)$ the full [formal local algebras through level 34](../../level34/README.md) are isomorphic after every ordinary anomaly-free finite flavour gauging in the triplet $SU(3)$. The parent isomorphism fixing the marked traces can be chosen equivariant. Indeed its prescribed part is equivariant, and the remaining compact representations admit invariant complements with the same characters. Restrict the map and its inverse to invariants. We use the [local gauging assumptions](../README.md#the-local-comparison), including the absence of extra point sectors. We make no assertion that every subgroup passes the anomaly test.

**Exactly one nontrivial subgroup up to conjugacy** retains a constraint from the product of two invariant factors on the line $(940,-609)$. It is the involution with signs $(-1,-1,1)$, preserving $\mathcal N=2$. The constraint survives arbitrary changes of primitive lifts and does not require equivariance of the daughter isomorphism. It forces [a simple zero](ORDERS.md) on three of the four invariant components of the first primitive in the quotient by marked expressions.

## Invariant factors

Let $V$ be the flavour triplet with polarization variables $x,y,z$. Use $S^j V$ for symmetric tensors of degree $j$. The first primitive has polarization $S^3 V$ and the scalar quadratic has $S^2 V$, suppressing the common determinant shift on the primitive. For a finite subgroup $\Gamma$ the mixed product modulo marked expressions is detected on invariant factors by
$$
 (S^3V)^\Gamma\otimes(S^2V)^\Gamma
 \longrightarrow (V\otimes S^4 V)^\Gamma ,
 \qquad v^3\otimes q\longmapsto v\otimes v^2q .
$$
This is the [rank descent test](../README.md#the-operator). It is one third of the gradient on the cubic, multiplied by the quadratic. Only the kernel in this domain can have an actual product in the marked algebra. An invariant sum of products of charged factors need not be in this domain.

Suppose there are at most two independent invariant quadratics. The test is injective for one. For two, write a kernel equation as $q_1\,dP_1+q_2\,dP_2=0$. Applying the Euler vector field and then differentiating gives
$$
 q_1 P_1+q_2P_2=0,\qquad P_1\,dq_1+P_2\,dq_2=0 .
$$
Since $d(q_1/q_2)$ is nonzero over the rational function field, both cubics vanish.

If the group contains an element of order greater than two, diagonalize it. A reciprocal pair implies eigenvalues $\lambda,\lambda^{-1},1$ with $\lambda\ne\pm1$, by the determinant. Only $xy,z^2$ are fixed quadratics. With no reciprocal pair at most one eigenvector has square of eigenvalue one. This leaves at most one fixed quadratic. If every element squares to the identity the group commutes and is simultaneously diagonal. The nontrivial possibilities are the involution and the full group of four determinant-one sign changes. In the latter the only invariant cubic is $xyz$, on which multiplication by any nonzero quadratic in the detector is injective.

For the involution the bases are
$$
 z^3,\ zx^2,\ zxy,\ zy^2,\qquad
 z^2,\ x^2,\ xy,\ y^2 .
$$
Write $P_{ijk}$ and $L_{ij}$ for the polarized primitive and quadratic as in the [parent formula](../README.md#the-operator). The $4\cdot4$ columns have rank 15. The only relation **modulo marked** is
$$
 P_{113}L_{22}-2P_{123}L_{12}+P_{223}L_{11}.
$$
Its actual value is a nonzero marked element by [nonvanishing in the parent](../../mixed/README.md#the-remaining-fifteen-products-are-nonzero). [kernel.py](kernel.py) checks the relation, ranks, three-dimensional support on the primitive and the [49 tabulated projections](kernel.txt). Any isomorphism respecting level and the marked expressions acts on the level-30 quotient by an invertible matrix. Tensoring with the identity on the quadratics must preserve this one-dimensional kernel. Comparing the three independent quadratic coefficients forces a common scalar on $P_{113},P_{123},P_{223}$ in the quotient. The component $P_{333}$ is unconstrained by this relation.

## Why changes of lift require a separate test

In the parent level-34 trace algebra the multiplication line is in the two-dimensional zero-diagonal space of $FECB_{14}$. Here $A,B,\ldots$ represent transposed Taylor row lengths $1,2,\ldots$ and the subscript counts letters. Take the [eight possible input diagrams](../../mixed/RIGID.md#every-compatible-marked-addition-has-zero-projection-here) at length twelve. Their unrestricted products with a quadratic have free rank 305, diagonal rank 189 and rank 191 after appending the two chart tests, by the [rational calculation](ambient.txt). Arbitrary sums on this larger space can reach both directions in the chart while vanishing on the diagonal.

For the actual relation let the three marked additions to the primitive be arbitrary, over the Laurent field in the loop parameter. Their combined product as above must have zero diagonal because the native products there have zero diagonal. Use the common constant kernel of the [marked algebra](../../level34/MARKED.md#exhaustion-and-constancy). Diagonal evaluation is ordinary evaluation of the trace recipes. It preserves the number of letters and the polarized Taylor slots. Retain length fourteen in the output, hence twelve on the additions. We prove the entire contribution in the indicated projection vanishes.

Let $X$ be the two-dimensional space on $x,y$. The relation has two copies of each of $x,y$ and one of $z$ in addition to the three determinant powers on the **Taylor flavour slots** and the dotted pair forming a right singlet. Thus its flavour counts are $(5,5,4)$ and under $GL(X)$ it transforms by the fifth determinant power. Project the equation to that component. This is legitimate even on arbitrary changes of lift, by compact projection of the entire input tensor with its exterior factor. It preserves the diagonal equation. Only six other slots remain, four $z$ and the two dots. In transposed Taylor notation these have types $(6),(5,1),(4,2)$ by multiplication of two symmetric rows. Of these only $(4,2)$ can occur beside $(5,5)$ in $(6,5,3,2)$. Removing $(5,5)$ leaves the diagram $(3,2)$ and a disjoint box. Adding this box gives $(4,2)$ once and neither of the other two possibilities. The required copy is nonzero because the parent product on the displayed tensor is nonzero.

All these projections can be made on labelled tensor powers by symmetric-group idempotents, before graded specialization. The two dot slots use the transposed convention for the right singlet. Multiplication uses only $X$ and leaves the six remaining slots unchanged. Thus the decomposition applies to the input, the diagonal and all intermediate maps with the same spectator idempotent. There are no extra physical flavours.

## Exactness on four planes

Use the Koszul complex of the three even commuting quadratics $L_{11},L_{12},L_{22}$. Its differential omits one exterior factor and multiplies the coefficient by that quadratic, with the alternating sign. It squares to zero. Keep total excess two, meaning two more Taylor slots than letters. Keep the fifth determinant power of $X$ in the full tensor and type $(4,2)$ on the remaining slots. The coefficient types follow by dualizing $\bigwedge^i S^2X$ against the fifth determinant power. For instance $\bigwedge^2 S^2 X$ has rows $(3,1)$ and $\bigwedge^3 S^2 X$ is the third determinant power. Each arrow on the coefficient types uses the unique horizontal pair with nonzero coefficient. Indeed on the exterior factors the map to one fewer factor tensored with $S^2 X$ followed by exterior multiplication is multiplication by the exterior degree.

| Exterior degree | $X$ rows | Letters | Diagrams | Free dimension | Diagonal dimension | Incoming free rank | Incoming diagonal rank |
|---:|---|---:|---:|---:|---:|---:|---:|
| 3 | $(2,2)$ | 8 | 10 | 113 | 113 | 0 | 0 |
| 2 | $(4,2)$ | 10 | 24 | 1,126 | 1,106 | 113 | 113 |
| 1 | $(5,3)$ | 12 | 30 | 4,502 | 3,981 | 1,013 | 993 |
| 0 | $(5,5)$ | 14 | 18 | 5,998 | 4,120 | 3,489 | 2,988 |

Here the free dimension counts universal protected trace recipes. The diagonal space consists of their four-plane values. The [two-field computation](checks.txt) gives lower bounds on ranks. The dimensions come from the independently computed [universal and finite tables](../../level34/data34.py), checked separately in every diagram. For the diagonal upper bound the symplectic stable image bounds the diagonal from above, and every such bound here is attained. Since consecutive arrows compose to zero,
$$
 \begin{aligned}
 113+1\,013&=1\,126,&1\,013+3\,489&=4\,502,\\
 113+993&=1\,106,&993+2\,988&=3\,981 .
 \end{aligned}
$$
All lower bounds are sharp in characteristic zero.

The projected changes of lift form an element of exterior degree one. Their diagonal lies in the kernel of the last arrow. Lift a preimage in exterior degree two on the diagonal to a ten-letter trace recipe and subtract its Koszul differential. The total product is unchanged, even before imposing the common relations. Each coefficient now has zero diagonal separately. For every horizontal predecessor of $FECB_{14}$, [marked rank equals diagonal rank](../../mixed/RIGID.md#every-compatible-marked-addition-has-zero-projection-here). Consequently none can contribute. This proves the line constraint with all marked changes allowed.

## Verification

[branch.py](branch.py) obtains the multiplicities of each $X$ type with $(4,2)$ by the horizontal strips $4,2$ minus $5,1$. On the six slots take the kernel of symmetrizing the first five inside paths symmetric on the first four and the last two. Normalize horizontal path weights to sum to one, with adjacent exchange ratio $(d-1)/(d+1)$ for the second box content minus the first equal to $d$. A box has content column minus row. Couple the new horizontal pair first, then move it past the six slots and resolve into paths for the old type followed by the pair. The rational expansion is checked on all paths.

[sequence.py](sequence.py) reconstructs the universal seven-plane basis and the four-plane coordinates for each prime. [sequence.cpp](sequence.cpp) multiplies on all blocks, checks the plane projections and both consecutive zero products and measures the ranks. The unrelated unrestricted rank test in [ambient.py](ambient.py) uses the [rational chart](../../mixed/line/README.md), checks the free kernel by an exact solve and attains full row ranks on the other two measurements.

Use the [parent dependencies](../../window/CHECKS.md) including GMP for the rational chart, and leave assertions enabled.

~~~sh
set -eo pipefail
python3 -BS kernel.py | diff -u kernel.txt -
python3 -Bu sequence.py | diff -u checks.txt -
python3 -Bu ambient.py | diff -u ambient.txt -
~~~
