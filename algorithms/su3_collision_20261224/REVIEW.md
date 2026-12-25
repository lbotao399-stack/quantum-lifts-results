# A coefficient test on both three-colour equations

[Main calculation](README.md) · [Scalar comparison](POLYNOMIAL.md) · [Ordered signs](bridge.py) · [Functional transport](pairing.py)

The rank lower bound in the main calculation uses the induced map to block cohomology. Here we produce an annihilator on the original equations before passing to the second page. Both arguments use the published two-colour result as an input.

## Input rows and units

Use the [fixed coefficient rows](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.tsv), [rule and proof](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md#a-functional-on-the-two-equations), [verification code](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.py) and [log](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.log) at excitation one. Write $A,B$ for the rows on the first and second equations. The 112 rows have derivative partitions $(1,1)$, $(2,1,1)$ and $(1,1,1,1)$ with counts $47,2,63$. The log's 62 entries in the second functional have nonzero polynomial coefficient at excitation one **before** the length cutoff. Exactly $1+37=38$ fit length twelve. Only these can contribute. The singlet identities in the published derivative convention are
$$
 A\widetilde Q_0+B\widetilde Q_1=0,\qquad B\widetilde Q_0=0.
$$
These identities include every invariant first correction and second primitive after projection to the relevant flavour and right-spin singlets.

For a divided jet with dotted orders $p,q$ let $I$ replace it by the [ordinary derivative jet](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/BPS.md#1-conventions) divided by $p!q!$. On the traceless block let $q_j$ denote the native operations with the restricted trace form. Then
$$
 \widetilde Q_0 I=2I q_0,\qquad
 \widetilde Q_1 I=\tfrac12 I q_1,\qquad
 \widetilde Q_2 I=\tfrac18 I q_2 .
$$
Here are details of the comparison.

* The classical operations on the series are the bracket with itself and half this bracket. The factorials turn the binomial derivative rule into divided splitting.
* For each labelled path, the [native operations](../n4_d2_20261219/WARD.md#the-ordered-integral) have coefficients $1/2,-1/12$ against the commutators of the native colour reconnection, after retaining both labelled reversals. Equivalently use $1,-1/6$ once per reversal pair. The [published paths](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/n4su2.py) give $1/2,1/24$ against their colour tensors. Raising the spoke indices gives brackets with the same outputs. The first bracket reverses its order, contributing $-1$, and each internal inverse pairing contributes $-1/2$ since the published metric is $-2\operatorname{Tr}$. Hence the colour factors relative to the native ones are $1/2,-1/4$. Multiplying with the path ratios gives $1/2,1/8$. The native [pair signs](../su3_d1_20261221/COMPONENTS.md#labelled-calculation) and [three-input expansion](../g2_d2_20261219/checks/components.py) use the same ordered differences. For the first fan the normalized derivative moments are $2\int_{0\le r\le s\le1}r^i s^j\,dr\,ds=2/((i+1)(i+j+2))$ for the two endpoint powers of input two. Translation gives input one. At three inputs the normalized moments agree by the [ordered change of variables](../n4_d2_20261219/WARD.md#the-ordered-integral). Only undotted three-input moments are needed here.
* [The check](bridge.py) compares the signs by expanding the incidence differences and separately extracting the three-variable Berezin coefficient from the complementary indices. It tests all $8^2$ and $8^3$ ordered assignments. This includes empty sets needed for differentiated ghosts. In three-colour matrix units the trace dual reverses the two indices and the central direction drops out of every bracket. The same check expands both colour expressions for every pair of output units. The ratios obey $2\cdot(1/8)=(1/2)^2$ as required by nilpotence. No new rescaling of the supercharge is made.

## Two equations in three colours

Use the even filtered [chain restriction](../centralizer_20261222/RANK.md), followed by projection to $t^k$ with every other central letter set to zero, and by the cyclic relabelling $(1,2,3)\mapsto(3,1,2)$. Denote its coefficients by $\pi_0,\pi_1,\pi_2,\ldots$. Projection is a chain map since every central generator is free and the fans have connected colour. In particular $\pi_0$ uses ordinary restriction. The first identities are
$$
\begin{aligned}
 \pi_0Q_0&=q_0\pi_0,\\
 \pi_0Q_1&=q_1\pi_0+q_0\pi_1-\pi_1 Q_0,\\
 \pi_0Q_2&=q_2\pi_0+q_1\pi_1+q_0\pi_2-\pi_1Q_1-\pi_2Q_0 .
\end{aligned}
$$
Take $T=L_3L_2L_1$ and let $P$ project onto the singlets of the block colour, the rotations of flavours one and two, and right spin. The cyclic relabelling is even. The triple translation is odd and anticommutes with every fan by simultaneous translation. Projection commutes with them. Applied after $I\pi_0$, $T$ takes the source to $(9,9,11;0,0)_{13}$, the equations to $(8,8,10;1,1)_{13}$ and $(7,7,9;2,2)_{12}$. The inputs to the row identities thus have exactly the required charges. Projection handles an arbitrary input, including nonsinglet corrections.

Write $a=A P T I$ and $b=B P T I$. The row identities imply
$$
 b q_0=0,\qquad b q_1=-4a q_0 .
$$
Also $b q_2$ on an undotted input vanishes. Each term of the direct three-input action has just two differentiated outputs. Neither translation nor the projection changes the list of positive derivative orders. Define the rows on the original first and second equations by
$$
 \Gamma=4a\pi_0+b\pi_1,\qquad \Lambda=b\pi_0 .
$$
Substitution gives the two identities on **all** inputs
$$
 \Lambda Q_0=0,\qquad \Gamma Q_0+\Lambda Q_1=0 .
$$
For example the two $b\pi_1Q_0$ terms cancel and the two $a q_0\pi_0$ terms cancel. Thus $\Lambda$ kills the entire first image from classical cycles and all boundaries, without choosing a first primitive. For any undotted classical cycle $U$,
$$
\begin{aligned}
 (\Gamma Q_1+\Lambda Q_2)U
 &=4a q_1\pi_0 U+b q_2\pi_0 U\\
 &=-8 A\widetilde Q_1 P T I\pi_0 U .
\end{aligned}
$$
The $\pi_2$ term drops out by the two classical equations. The $\pi_1$ terms cancel by the displayed row identity. The same formula kills $Q_0 H$ by the native nilpotence relations through order two. More explicitly $(\Gamma Q_1+\Lambda Q_2)Q_0=-\Gamma Q_0Q_1-\Lambda Q_1^2-\Lambda Q_0 Q_2=0$. On the block itself the identical argument with $\pi_0=1$ and $\pi_1=\pi_2=0$ shows $4a q_1$ kills undotted classical boundaries. It is therefore legitimate to replace $\pi_0 U$ by its specified representative in cohomology.

For the discriminant product, $I\pi_0[U]=324^2[((w_2)^3)^2O_1]$. Each $L_i$ kills the graviton. The primary and its triple translate are flavour singlets, and the third graviton is invariant under the retained two-flavour rotation. The translated state is a right-spin singlet. Thus $P$ fixes the chosen representative after translation. The [four coefficients](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md#four-input-coefficients) give
$$
 72\cdot286720\,(6,-1,-1,6)
 \begin{pmatrix}-2\\1\\-1\\0\end{pmatrix}
 =72\cdot286720\cdot(-12)=-247726080 .
$$
For $Q_0 X=-Q_1U$ this proves
$$
 \Lambda Q_2U=0,\qquad
 \Lambda Q_1X=\Gamma Q_1U=8\cdot324^2\cdot247726080 .
$$
The corresponding positive number in the published tilded equations is $26005292974080$. The sign change from the four-coefficient value comes from the odd triple translation. The second test involves only the two functional identities and the chain map equations. It does not assume injectivity of any restriction in positive loop order.

## Checks on the upper bound

1. Reduction modulo the two scalar generators is performed on polynomial cochains. A nonzero reduced covariant could evade evaluation on a dense orbit if the nilpotent fibre were nonreduced. Independence of $e,e^2$ and the complete intersection argument in [the shift proof](POLYNOMIAL.md#bounds-on-polynomial-generators) exclude this. The homogeneous weight estimate uses all eight adjoint components. [Dynamic programming](bounds.py) maximizes the actual weights with the exterior cutoffs independently of the inequality. In the second target the maximal shift is 36 against $\theta_1=32$ at $k=24$. The largest degree of the two-open error term is $36-2-3=31$.
2. The double-root test keeps the component where the singleton belongs to the double pair. Only the block gap is a unit there. The diagonal polynomial calculation retains the component on the entire ramified base. Discarding this branch or restricting only on regular scalars would miss possible kernel classes.
3. In the coordinates $x=a/t$ and $y=$ central divided by traceless component in the auxiliary plane, the three points of [the interpolation proof](WALLS.md#simultaneous-interpolation) are $(0,0),(3,-1),(-3,1)$. The independent test expands $x^p y^q$ in the two translated coordinates at each point using binomial coefficients. It checks all 7,836 rows of 78 nonempty matrices at the limiting degrees for $n\le16$ by rational rank. At larger degrees the same polynomials homogenize by the first coordinate nonvanishing at all three points. This check includes $M>r+1$.
4. The source count uses the complete published derivative-free basis. The [two full-adjoint Euler checks](DIMENSIONS.md#independent-test-from-the-three-colour-adjoint) use no block basis. In the first sign the two methods of counting odd block classes in [counts.py](counts.py) give identical multiplicities by excitation and graviton degree. In the other sign the missing scalar–fermion trace removes one dimension for each of four spectator choices.

## Inputs and commands

The [pinned diagram repository](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/tree/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps) supplies the earlier block results. Their [hashes](inputs.sha256) are relative to its `subject/physics/bps` directory. The default [replay](check.py) is offline and checks the new finite identities. To also verify the input bytes and the derivative support in the original table, point `--bps` to that directory at the indicated commit. This reads the published results without any two-colour scan.

~~~sh
python3 -B algorithms/su3_collision_20261224/check.py
python3 -B algorithms/su3_collision_20261224/check.py --bps "$diagram/subject/physics/bps"
~~~

The [receipt](receipt.txt) lists the commands, input pins and digests. The new proof is analytic. Finite tests check its identities and bounds and do not replace the comparison proof.
