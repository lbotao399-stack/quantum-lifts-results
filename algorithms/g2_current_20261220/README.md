# The physical current on the $G_2$ second differential

Use the physical supercharge $Q=Q^4_-$, the Yang–Mills coupling $g_{\rm YM}$ and the [canonical field convention](CURRENT.md). Here $Q_0$ splits a letter by the bracket. The [ordered operations](../g2_d2_20261219/KERNEL.md) $Q_1,Q_2$ act on two and three input letters respectively. In the undeformed unitary $\mathcal N=4$ theory at the perturbative cusp, under the local normal-product and Ward hypotheses there, the [level-36 singlet](../g2_d2_20261219/README.md) gives a nonzero **physical** obstruction. With $O_0$ the specified length-thirteen representative and $Q_0O_1=-Q_1O_0$, the induced charge on the second page obeys

$$
\boxed{
[g_{\rm YM}^3]\,Q_{\rm induced}[O_0]
=-\frac{1}{256\pi^3}[Q_2O_0+Q_1O_1]\ne0 .
}
$$

The square brackets on operators denote cohomology classes, and those on coupling powers extract coefficients. The two-loop label refers to the relative supercharge after removing its leading coupling. The first positive coefficient for this pair in the physical radial bound is at **power six** of the canonical coupling. The single component here extends to the [64 Taylor components](../g2_d2_20261219/README.md#rank-on-the-whole-taylor-multiplet) by the centralizer action proved below. [Its exact Gram determinant expression](#physical-pair) is below.

* [Current, connected vertices and normalization](CURRENT.md)
* [All derivative ambiguities and the direct $Q_2$ term](JETS.md)
* [Finite-colour ranks, homogeneous freedom and ordered kernels](../g2_d2_20261219/README.md)
* [Execution receipt](receipt.txt)

## Completing the first equation

The two dotted counts are written first. The source has weight $(0,0;6,6,6)$. Its first correction has weight $(1,1;5,5,5)$ and length twelve. The obstruction has weight $(2,2;4,4,4)$ and length twelve. Continue with the transposed Taylor diagrams $S=(6,6,6)$, $V=(5,5,5,2)$ and $W=(4,4,4,2,2)$ of the [rational proof](../g2_d2_20261219/README.md#complete-taylor-routing).

The correction specified there on $V$ uses only letters of sizes one and two. To compare the current we need a size bound also on the other diagrams. Write $\bar P_0$ for each of the six reverse shears replacing a dot by a flavour, and $\bar P_1$ for its [formal line correction](../n4_d2_20261219/WARD.md#the-line-integral). The superscript $\dagger$ on the leading operation denotes the free radial adjoint, the forward shear replacing that flavour by that dot with the divided coefficient. For this paragraph let $A$ be the sum of $\bar P_0^\dagger\bar P_0$ over these six choices. The identities of the ordered kernels give
$$
\begin{aligned}
\bar P_0 O_0&=0,\\
\bar P_0 Q_1 O_0&=-Q_0\bar P_1 O_0,\\
A Q_1 O_0
&=Q_0\sum_{\substack{\text{three flavours and two dots}\\\text{reverse shears}}}
\bar P_0^\dagger\bar P_1 O_0 .
\end{aligned}
$$
The last sign follows from anticommutation with the forward shear. No physical higher shear has been specified.

On the flavour and dotted singlet with these two dots the diagonal contraction gives $2\cdot3=6$. The other terms exchange a flavour with a dot, with the signed tensor permutation. Indeed the dot is changed to an even flavour before a different slot is changed back, leaving the sign for crossing the intervening odd slots. Thus the scalar on a diagram $t$ is six plus its total content minus the two separate total contents of $(5,5,5)$ and $(2)$. Content of a box is column minus row. The dotted singlet is a horizontal pair in these signed slots. Its only placements give
$$
\begin{array}{c|r|r}
t & \text{added contents} & A\\ \hline
(5,5,5,2)&-3,-2&0\\
(6,5,5,1)&5,-3&7\\
(7,5,5)&5,6&16
\end{array}
$$
The right side before applying $Q_0$ lies in the orthogonal complement of $\ker A$ by adjointness. Since $7(23-7)=16(23-16)=112$, take
$$
O_1=(O_1)_V-
\frac{23-A}{112}
\sum_{\substack{\text{three flavours and two dots}\\\text{reverse shears}}}
\bar P_0^\dagger\bar P_1 O_0 .
$$
The line operation combines two letters of sizes $i,j$ into one of size $i+j-1$. The leading shears preserve each size. Therefore every monomial in this choice of $O_1$ has at most one letter of size three and all others of size at most two. The tests of [JETS.md](JETS.md) cover every active pair, including a possible curvature letter. This constructs a particular solution without restricting the homogeneous freedom.

For the divided charge $q=(4\pi/g_{\rm YM})Q$ the physical corrected source through power one is $O_0-i g_{\rm YM}O_1/(8\pi)$. At power two of $q$, the part with two dots of each sign is
$$
-\frac{1}{64\pi^2}Q_2O_0+
\left(-\frac{i}{8\pi}\right)^2Q_1O_1
=-\frac{1}{64\pi^2}(Q_2O_0+Q_1O_1).
$$
The zero-dot part is a classical cycle at length fourteen in $S$ and is exact since $39069-23360-15709=0$. No other dot change occurs. Restoring $g_{\rm YM}/(4\pi)$ gives the displayed physical coefficient.

## The full first-page freedom

At fixed $R_i+J_L=6$ for all three flavours, take every dotted and flavour singlet. With $s$ now the common absolute dot count, their weights are $(s,s;6-s,6-s,6-s)$ and $Y=18-s-2J_L$ for letter number $Y$. Thus $0\le s\le6$, subject to nonempty letters. The external states have

| | $E$ at the cusp | $J_L$ | $R_1=R_2=R_3$ | Dotted spin |
|---|---:|---:|---:|---:|
| Source | $31/2$ | $5/2$ | $7/2$ | 0 |
| Image | $16$ | $2$ | $4$ | 0 |

Use the physical graph on $H(Q_0)$ with the free radial form. More explicitly, for the operator $2\{q,q^\dagger\}$ put the tree harmonic columns first and write the full blocks as $A,B,C,D$ in row order, with $D(0)$ invertible on the orthogonal complement. The small invariant subspace is the graph with lower matrix $Z$, where
$$
C+DZ=Z(A+BZ),\qquad Z(0)=0.
$$
At each positive order solve by $D(0)^{-1}$. Use the interacting radial metric for the orthogonal complement. All exact centralizer generators and both physical supercharges preserve these two subspaces since they commute with the positive bound. An intertwiner between zero and invertible leading blocks vanishes successively in each coefficient. On the small graph the divided charge has zero constant coefficient. Divide by one coupling and repeat for its leading differential, giving the second-page harmonic space. This uses the full matrices, also when different lengths mix. See [the graph construction](../su3_primary_20261220/WARD.md#the-finite-mixing-equations).

For clarity, solving $Q_0O_1=-Q_1O_0$ and taking the next class gives the induced matrix even if these representatives are not harmonic. Remove a classical boundary in the source by subtracting the full divided charge on its preimage. This changes no image by nilpotence. Project the corrected source to the small graph. Its residual begins at second order, so the leading projection of that residual is the classical harmonic projection. The first-order change of the source on the graph adds a first image. Projecting once more to the next graph kills precisely that freedom. A finite renormalized frame change beginning with the identity cancels by the same calculation. In particular all first homogeneous solutions at every $s$ are allowed.

The leading superconformal centralizer operators are the two shears, the traceless even rotations and the translations and adjoint lowerings of [the physical dictionary](../su3_primary_20261220/CHANNEL.md#physical-centralizer-at-leading-order). Their free actions on the Taylor slots use only the adjoint bracket, and the same actions hold for $G_2$. In the normalization check there one may test nonzero brackets in the long-root subalgebra. Commuting the exact operators through the graph charge at its first nonvanishing order proves graded commutation of each induced differential with these leading actions on its page. Since each leading generator has a definite dot shift, this holds for each separate shift of a differential.

Consequently the [highest-weight routing](../g2_d2_20261219/README.md#complete-taylor-routing) applies to the physical page maps. In dotted-first order the highest weights of $S,V,W$ are respectively
$$
(3,3;4,4,4),\quad(4,4;3,3,3),\quad(5,5;2,2,2).
$$
The leading charge on classical cohomology increases each dot count by one. The only incoming diagram into $W$ is $V$. The [complete first-equation space](../g2_d2_20261219/README.md#the-homogeneous-corrections) at $V$ has $296789-147710=149079$ kernel directions. The $149060$ tested boundaries and the quadratic products span this kernel. At $W$ the [four product columns](../g2_d2_20261219/RANKS.md#the-target-over-the-rationals) span its entire $262452-167213-95235=4$ dimensional cohomology.

The first physical map kills these products. In fact its pair action on one translated quadratic or two such factors induces zero. The third row of the transposed diagram is at most two by the hook rule and the Littlewood–Richardson inequality. A first image requires all three flavours on a dotted-first highest vector, hence a third row of size at least three. To treat $m$ factors, sum the actions on each pair with all other closed factors restored in the graded order, subtracting $m-2$ times the sum of the individual actions. This counts every two-letter choice exactly once. Each summand is classically exact by the one- and two-factor test and the graded Leibniz rule for $Q_0$. It also follows from the [separated protected insertions](../su3_primary_20261220/WARD.md#two-separated-ward-tests) of the quadratic stress-tensor multiplet. Thus no first image enters $W$, and all four columns are first cycles. There is no incoming first image into $S$ since its zero-dot vector cannot be reached. The first-equation solution gives outgoing closure.

The second map of dot increment two on $S$ has only the diagram $W$ by the same highest-weight argument. The other possible physical increment is zero. It has only $S$ as target and that length-fourteen space vanishes. In the $W$ projection the two [kernel calculations](../g2_d2_20261219/KERNEL.md#relative-coefficient-in-the-multiplicity-spaces) have relative factor $-672/5$. On the first rational dual, extracting the same common nonzero factor as there, the test is
$$
-\frac{672}{5}\,29-121\equiv18+130\equiv148\pmod{251}.
$$
This is the reduction of the two rational terms, not an equality of their rational coefficients to the selected integer representatives. The two terms fail classical closure separately in $41313$ coordinates modulo $251$. Changing the first solution by a cycle does not change the classical split of its first-order image. The projection of the corrected sum is nonzero after all homogeneous changes by the complete first-image computation above.

## Excluding a second incoming column

An additional source of a physical second map into the same $W$ could have dot increment zero. It would have to be $W$ of length eleven. To exclude it, use the [chain endomorphism $F$](../g2_d2_20261219/RANKS.md#a-classical-chain-endomorphism), the sum of lowering and returning via the two one-box parents $(4,4,3,2,2)$ and $(4,4,4,2,1)$ in the indicated branching coordinates.

For a zero-increment map the centralizer intertwining implies intertwining for $F$. Indeed it acts on each Taylor summand by a multiplicity matrix times the identity on Taylor slots. The one-box inclusions in the physical translation and lowering are nonzero tensor maps on both allowed branches. They are the specialization of the horizontal or vertical slot operations in that calculation. Equivalently the parent and child occur in the signed tensor space, and the one-box Young matrix units on the child are nonzero there. Taking any nonzero Taylor coefficient in the commutation identities gives the same identities on the reduced matrices. Any change of branching scalar occurs on both sides. The two graded signs cancel on a return. All these operations pass to the second page by their first-page commutation.

Over the rationals localized at $251$, divide each classical cohomology module by its torsion. The reduction of this free module is an $F$-equivariant subquotient of cohomology modulo $251$. To check this, a cycle reducing to a boundary differs from a lifted boundary by $251$ times a vector which is itself a cycle. Hence reduction of integral cohomology modulo $251$ injects into the residue-field cohomology, and we may then quotient by the image of torsion.

At length eleven the [six tested columns](../g2_d2_20261219/RANKS.md#the-adjacent-lengths) surject onto the latter cohomology before taking that subquotient. Their $F$ matrix has characteristic polynomial
$$
(x-14)^2(x-18)^2(x-26)(x-31),\qquad
\det F_{\rm six}\equiv53\pmod{251}.
$$
At length twelve $F$ vanishes on all four residue classes. Thus the length-eleven action on the free module is invertible at $251$ and the length-twelve action reduces to zero. The equation on a matrix $B$ from eleven to twelve is
$$
B F_{11}-F_{12} B=0.
$$
Its coefficient matrix reduces to an invertible one, including on any smaller actual length-eleven space. On the six-column presentation the determinant reduces to $53^4=45\bmod 251$. The two rational characteristic polynomials are relatively prime by reduction, hence stay relatively prime over $\mathbb C$ and on all invariant subquotients. In particular the second-page intertwiner vanishes. This rules out the extra column without presuming an exact multiplicity of six.

## Physical pair

Use the positive bound $\Delta=2\{Q,Q^\dagger\}=E-2J_L-R_1-R_2-R_3$ in radial quantization. On the zero-dot singlet source the classical multiplicity is $44798-21437-23360=1$. Let $z$ be the $W$ component of $Q_2 O_0+Q_1 O_1$ in the given metric and divided letters. The full second-page image of this source is in $W$, and no other source contributes there. Different Taylor summands and different lengths are orthogonal in the free radial form. This follows from the mutually adjoint leading shears and even rotations, and the free field-number grading. Thus this column is an isolated singular direction, even if other unrelated second maps occur at the same charges. The square of the second differential is zero, so its image has no outgoing action and the source is orthogonal to the preceding image.

For a list of independent cochain columns $B$ let $G(B)$ be the free Wick Gram matrix, and $G(B,u)$ that of the list with $u$ appended. For a letter of size $k$ and dotted degrees $p,q$ use the factor $(k-1)!/(p!q!)$ times the supplied compact colour form in a matching jet, zero for different jets. Pair products by every graded Wick matching. Use the physical singlet component of the [path frames](../g2_d2_20261219/FRAMES.md) throughout. Take $B_S,B_W$ to be the first independent columns of the actual $D_{12}(S),D_{11}(W)$, respectively, in that order of coordinates. Their column counts are $21437,167213$. The [unit minors](../g2_d2_20261219/RANKS.md) give equivalent choices. The free norm squared on classical cohomology is
$$
\langle u,u\rangle_0-
\langle u,B\rangle_0 G(B)^{-1}\langle B,u\rangle_0
=\frac{\det G(B,u)}{\det G(B)} .
$$
There is no further first-page subtraction in these two spaces. The invariant-graph construction then gives the same first positive coefficient for both members,
$$
\boxed{
[g_{\rm YM}^2]\Delta=[g_{\rm YM}^4]\Delta=0,\qquad
[g_{\rm YM}^6]\Delta=
\frac{\det G(B_W,z)\,\det G(B_S)}
{32768\,\pi^6\,\det G(B_W)\,\det G(B_S,O_0)}>0 .
}
$$
Indeed $2/256^2=1/32768$. Each determinant is strictly positive by independence and the positive radial form. This expression retains the normalization of every field. Its value is unchanged by scaling the chosen source together with its image. The determinants have not been expanded to a single rational number. No strength of an instanton effect follows.

## Checks

With Python 3.13 and python-flint 0.9.0 run from this directory

~~~sh
python3 -B colour_test.py
python3 -B jets.py
python3 -B ordered.py
python3 -B channel.py
~~~

[The receipt](receipt.txt) includes a fresh `--quick` replay of the [original kernel and dual verifier](../g2_d2_20261219/verify.py). For the complete rank and saturation runs see the [original full receipt](../g2_d2_20261219/receipt.txt) at [the fixed input revision](https://github.com/lbotao399-stack/quantum-lifts-results/tree/d46d3cafc1c8f05e549ddc0cae39520ad2a4c3f2/algorithms/g2_d2_20261219). The checks here use direct rational jet and colour matrices, then read the hashed rank and physical calibration receipts. They do not simulate a renormalized field theory or independently recompute the large Gram determinants.
