# How many generators does the index force?

[Ordered calculation](README.md) · [Physical inputs and index formula](../INDEX.md) · [Reproduction](CHECKS.md)

Gauge the common cube-root phase and a flavour exchange in the $\mathcal N=1$ sum-of-cubes theory. At level $j=2(E+J_L)=18$ and right spin zero the signed index, the weak limit and a count of all possible products force **at least two bosonic generators outside the higher-colour image**. This first inequality does not require matching either quantum current. Resolving a pair of flavour charges also forces twelve fermionic generators. If the rank comparison preserves products, eleven more bosonic directions are forced.

| Information used for the weak upper bounds | Charge conjugation and translations | Also resolving the exchanged charges | Also preserving products |
|---|---:|---:|---:|
| Tree cohomology | **2** | **14** | **25** |
| Through $d_1$ | 147 | 147 | 158 |
| Through $d_2$ | 159 | 159 | 170 |

Each entry bounds the same quotient under the stated hypotheses. The columns and rows are alternatives. A generator here is a conformal primary modulo the rank image and all additive products, with supersymmetry descendants allowed. The table combines bosons at $(E,J_L)=(8,1)$ and fermions at $(17/2,1/2)$. No index entry proves that a specified second-order representative stays short.

## The finite symmetries

Use simply connected colour $SU(N)$, a spin theory, and the three [adjoint chiral multiplets](../BIRTH.md). The common cube root acts on all three antichiral scalars by $\omega$. Exchanging $X,Y$ acts also on their duals $A,B$. The two transformations commute. The product generates a group of order six. The scalar eigencharges modulo six are $(2,2,5)$. The left Weyl fermions have charges $(-2,-2,1)$. The gaugino is neutral.

Writing $\Delta s_1,\Delta s_3$ for the sums of the Weyl charges and their cubes including colour multiplicities, the [spin times cyclic anomaly conditions, equation (1.2)](https://arxiv.org/abs/1808.02881) for order $n$ are
$$
 (n^2+3n+2)\Delta s_3=0\pmod{6n},\qquad 2\Delta s_1=0\pmod n.
$$
For $n=6$ the sums are $-3(N^2-1),-15(N^2-1)$ in that order. The cubic test is $-840(N^2-1)=0\bmod 36$. For the common phase alone $n=3$ and both sums are $-3(N^2-1)$, giving $-60(N^2-1)=0\bmod 18$. Both tests hold precisely for $3\nmid N$. For opposite phases the two sums vanish identically. Using the [adjoint instanton index](../BIRTH.md#what-a-physical-test-would-measure), the mixed colour coefficient is $2N(-3)=-6N$ for either common choice, and zero for opposite phases.

Use ordinary finite gauging on local operators without attached defects. A flat cyclic bundle on the linking three-sphere is trivial. The remaining gauge constraint averages over the group. On $S^3$ times the index circle this is equivalently the sum over temporal holonomies divided by the group order. We use no statement about additional defects, other global forms of colour or general background bundles for residual symmetries.

## Physical hypotheses

1. Use the [unitary weak branch, protected index and finite spectral window](../INDEX.md#physical-inputs), with the same hypotheses on translations at both ranks. Require charge conjugation $\mathsf C$ and the gauged flavour transformations to commute with the supercharge. In the weak limit physical multiplicities are bounded above by the indicated cohomologies, including primary projections. The tree row uses only the leading charge, its radial adjoint and translations. The two stronger rows require the indicated induced constraints. Further pairings are allowed.
2. Require a linear comparison through a sufficiently large finite colour number at the same physical charges, preserving $\mathsf C$ and inducing a map modulo translations. Use a product on local cohomology which adds the charges, respects the symmetries and obeys the translation Leibniz rule. Count proper products of positive-level operators. The first column allows the maximum possible span of these products at four colours.
3. For the second column require the comparison to preserve the split into neutral and paired nontrivial charges described below, and use the equivariant parent product. For the last column assume also that the product has the usual weak limit on the protected factors and that any compared class in the large-colour product span maps into the finite product span modulo translations. This last condition holds for a multiplicative comparison on the relevant sector.

## Isolating the two energies

The two allowed translations form a right doublet of level three. Use $I(j,J_R)$ for a symmetry-resolved signed multiplicity before removing translations. Inverting the translation character gives $I(18,0)-I(15,1/2)+I(12,0)$. Average the ordinary trace and the trace with the exchange inserted in the [colour permutation formula](../INDEX.md#counting-the-colour-invariants). The common phase is already trivial on these levels.

| $\mathsf C$ | $I(18,0)$ | $I(15,1/2)$ | $I(12,0)$ | Primary index |
|---|---:|---:|---:|---:|
| $-$ | 191 | $-78$ | $-36$ | 233 |
| $+$ | $-166$ | 143 | 64 | $-245$ |

Write $g=Y+p$ in the [level-18 grading](../CENSUS.md#the-ordered-matrix) with $Y$ letters and $p$ derivatives of each dotted sign. Then $2J_L=9-g$ and $E=9-J_L$. For negative $\mathsf C$, grade five vanishes and only grade nine can supply other bosons besides grade seven. For positive $\mathsf C$, grade six contains the only possible fermions besides grade eight. The weak ceilings on primary multiplicities are

| Sector | Tree | Through $d_1$ | Through $d_2$ |
|---|---:|---:|---:|
| Four colours, $-$, grade nine | 93 | 85 | 85 |
| Large colour, $-$, grade seven | 127 | 97 | 85 |
| Four colours, $+$, grade six | 21 | 20 | 20 |
| Large colour, $+$, grade eight | 232 | 118 | 118 |

For example the negative-sign primary index requires at least $233-93=140$ grade-seven bosons at four colours since fermions can only increase this requirement. The high-colour ceiling leaves $140-127=13$ beyond the comparison. Similarly the raw positive-sign differences are $245-21-232=-8$ and $245-20-118=107$.

## The lower operators

The common phase requires a level divisible by three. A positive level is at least four since a single traceless letter gives no singlet. Thus proper products can only use factors at levels $6,9,12$. Take a binary split, grouping further products into one of the factors. Modulo total translations one may move every derivative onto the second factor with a minus sign. The $m$ relative derivatives form the symmetric right spin $m/2$. For factor levels $j_1,j_2$, highest left spins $J_{L,1},J_{L,2}$ and right spins $J_{R,1},J_{R,2}$ the necessary conditions are
$$
 \begin{aligned}
 j_1+j_2+3m&=18,\qquad J_{L,1}+J_{L,2}+m/2=J_L,\\
 |J_{R,1}-J_{R,2}|&\le m/2\le J_{R,1}+J_{R,2},\\
 J_{R,1}+J_{R,2}-m/2&\in\mathbb Z .
 \end{aligned}
$$
Each allowed right-spin coupling has multiplicity one. Multiply the signs of $\mathsf C$. The [complete lower calculation](lower.py) yields only the following tree channels. Labels give $(j,2J_L,2J_R,\mathsf C)$.

| Target | First factor | Second factor | $m$ | Tree ceiling | Through $d_1$ |
|---|---|---|---:|---:|---:|
| Boson, $-$ | $(9,0,1,-)$ | $(9,2,1,+)$ | 0 | $11\cdot1$ | 11 |
| Fermion, $+$ | $(6,0,0,+)$ | $(12,1,0,+)$ | 0 | $2\cdot6$ | 0 |

This gives the first-column bosonic bounds $13-11=2$, $233-85-97-11=40$, $233-85-85-11=52$. The fermionic bounds are $0,107,107$.

## The exchanged flavour charges

Use the parent symmetry $D=\operatorname{diag}(\omega,\omega^{-1},1)$ on scalars. The exchange conjugates $D$ to $D^{-1}$. The projector $(1+D+D^2)/3$ commutes with the finite gauging. Its kernel on invariant operators is the paired nontrivial sector. This uses an invariant projector. A single $D$ need not act on the gauged Hilbert space.

The exchange identifies the two nontrivial eigenspaces, so their invariant combination has the dimension of either one. The positive-sign index in this sector is $-120-87+36=-171$. At tree level at most $3\cdot4=12$ other fermions occur at four colours, and at most $3\cdot49=147$ grade-eight primaries at large colour. Both possible lower factors of the positive-sign product are $D$-neutral by [direct projection](products9.py). Their product is neutral. This leaves
$$
 171-12-147=12
$$
fermionic generators already at tree accuracy. For the two stronger rows the unseparated positive-sign bound of 107 is attained by adding the two sector bounds, 75 and 32.

## Subtracting products only once

All eleven possible bosonic products have independent counterparts at large colour. At level nine in either sign the primary space has a single fermionic spin type from the displayed factor table and no bosonic type. Hence the signed index saturates both tree ceilings. A level-nine word has at most four letters and no relevant trace identity. The factor spaces with dimensions eleven and one persist at both ranks, allowing arbitrary mixing inside either space.

Multiply their weak-limit representatives and reduce modulo boundaries and translations. The ranks in [the six exchange blocks](products9.py) are $2,3,0,2,2,2$ both before and after identities. They sum to eleven. Independence in the limiting quotient implies independence for sufficiently weak coupling under the stated product and metric conditions.

Let $V$ be the physical primary space at large colour, $P$ its product subspace, and $W\subseteq V$ the subspace on which comparison is defined. If $W\cap P$ maps to products at four colours, the rank of the comparison **modulo finite products** is bounded by
$$
 \dim W-\dim(W\cap P)\ \le\ \dim V-\dim P .
$$
Thus one subtracts at most $127-11$ independent large-colour generators at tree accuracy. At four colours subtract at most eleven products. This gives
$$
 (233-93-11)-(127-11)=13 .
$$
Through the other two constraints this becomes 51 and 63. Together with the fermion bounds $12,107,107$ one obtains $25,158,170$. No assumption of surjectivity on the lower operators is necessary.
