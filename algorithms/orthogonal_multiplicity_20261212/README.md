# Ten simultaneous primitive multiplicities in the even orthogonal trace complex

The [prospective registry](https://github.com/lbotao399-stack/quantum-lifts-results/blob/ca518b856f9595e513084544b56e8ea67b3616c6/algorithms/orthogonal_multiplicity_20261212/REGISTRATION.md) fixes the same three gauge dimensions and the same charges for all ten lines. The following are lower bounds on the **multiplicity** in the joint classical quotient, with one member of each line in each row.

| Gauge group | Flavour-first weight | Native length | Level | Registered primitive copies certified | Formal lift status |
|---|---|---:|---:|---:|---|
| SO(150) | (79,41,41;0,0) | 160 | 322 | 10 | Unknown |
| SO(152) | (81,41,41;0,0) | 162 | 326 | 10 | Unknown |
| SO(154) | (83,41,41;0,0) | 164 | 330 | 10 | Unknown |

The spin-zero control is also separated but is left uncounted. All thirty certificates are explicit finite sums given below with rational coefficients in [members.json](members.json). We do not expand the factorial-size determinants into text. The [independent calculation](check.py) reconstructs every entry of the three pairing matrices by differentiating polynomials in three variables and checks all 435 member pairs. [Audit](audit.json) · [Receipts](receipt.json)

## What the functionals must detect

Work over the rationals in the defining trace convention. The defining dimension is $N$, the minor size $D=N+1$ and the terminal Taylor degree $L=N+11$. At length $Y=L-1$ the only non-scalar letter is one two-flavour divided jet with native variation the commutator of the corresponding scalars. See the [native rules](../orthogonal_first_relation_20261212/letters.json). The differential of every length-$Y$ trace lift of a closed finite word vanishes after specialization. We test this stable derivative as a formal polynomial on **the space of finite-colour identities**. There are now identities in the source as well. Independence of the choice of lift requires the detector to kill the differential of *all* these identities.

The proof has three parts, each needed before testing any numerical matrix.

1. [All syzygies of the marked determinant presentation](SYZYGIES.md). At degree $L$, the second fundamental theorem supplies determinants of size $D$ with ten further contractions. The first two modules in the symmetric determinantal resolution prove that only the two-column relations and differences of Laplace expansions, including arbitrary additional edges, need be checked. This concerns the presentation of the entire ideal component. No assumption of independence of these determinants is made.
2. [Path functional and cofactor proof](CONGRUENCE.md). Polarize all skew fields. Read the paths between determinant endpoints and set closed components to zero. The explicit signs and factors of two in that file make the functional annihilate the two families of syzygies and every derivative of a source identity. The required covariance identities are proved below.
3. [Complete lower span and registry](EXCLUSIONS.md). Even products have a closed trace spectator in the derivative. For products of two odd invariants the full two-epsilon path bound gives third row at most 21. Our third row is 41. The derivative test kills all classical boundaries, stable classes, descendants and previously registered families together. At this length the older extremal determinant sources would require third row at least 45. All gauge and flavour actions, variations of rank and representative changes are included.

## Polynomial on the path coefficients

Use marker variables $x=(x_1,x_2,x_3)^t$ for the three scalar labels. Write $M(x)$ for a two by two matrix of formal power series with no constant term and $M(-x)^t=-M(x)$. Its homogeneous piece of degree $i$ is $M_i$. The odd pieces are symmetric. Write $q$ and $f$ for the degree-two and degree-four parts of $\det M$. Thus

$$
q=\det M_1,\qquad
f=\operatorname{Tr}(\operatorname{adj}(M_1)M_3)+\det M_2 .
$$

Write $q(x)=x^t Bx$. Let $C$ have as its three rows the coefficients of $x_1,x_2,x_3$ in $M_1$, each in entry order $11,12,22$. Temporarily invert $\det B$. The Laplacian uses $B^{-1}$, namely $\Delta_q=\sum_{i,j}(B^{-1})_{ij}\partial_i\partial_j$. The harmonic quartic is

$$
H=f-\frac{q}{14}\Delta_q f+\frac{q^2}{280}\Delta_q^2 f.
$$

Indeed $\Delta_q(q u)=14u+q\Delta_q u$ for a quadratic $u$, and $\Delta_q q^2=20q$. Thus $\Delta_q H=0$ and adding any $qu$ to $f$ leaves $H$ unchanged. Decompose the **one fixed polynomial** of degree twenty as

$$
 H^5=\sum_{s=0}^{10}q^s T_{20-2s},\qquad
 \Delta_q T_{20-2s}=0 .
$$

For harmonic $T_l$ of degree $l$, direct differentiation gives
$\Delta_q(q^s T_l)=2s(2l+2s+1)q^{s-1}T_l$.
This solves the decomposition uniquely by successively peeling off the largest $s$. The independent program uses exactly this recurrence.

For each component use the following detector polynomial, with $u=(1,0,0)^t$ and $p=(N-132)/2$:

$$
 P_l(M)=\det C\,(\det B)^{20}\,q(u)^p
 \big(q^{(20-l)/2}T_l\big)(u).
$$

These are actual polynomials. The five quartics require at most ten inverse matrices in a term. For the decomposition, each component extraction is a linear combination of the operators $q^i\Delta_q^i$, $0\le i\le10$. Indeed these act triangularly on the eleven terms by the displayed derivative identity, with nonzero diagonal. Thus at most ten further inverses occur. The twentieth determinant power clears every denominator, so the result extends even to singular $B$.

Under $M\mapsto g(x)M(x)g(-x)^t$ with $g(0)=1$, the determinant gains the factor $\det g(x)\det g(-x)=1+u_2(x)+\cdots$ with $u_2$ quadratic. Hence $C,B$ are unchanged and $f$ changes by $q u_2$. This proves every positive-mode identity, including scalar transformations. For constant $g$, $\det C$ acquires $\det(g)^3$, both $q$ and $f$ acquire $\det(g)^2$, and $\Delta_q$ acquires $\det(g)^{-2}$. Therefore the total determinant exponent is

$$
3+6\cdot20+2p+2\cdot5=133+2p=D.
$$

This also gives degree $D$ in the coefficients of $M$. The total scalar weight is larger by ten because the five copies of $f$ use four rather than two labels each. For the flavour change $x\mapsto A x$ the determinants $\det C,(\det B)^{20}$ acquire powers one and forty of $\det A$. The tensor evaluated at $u$ contributes degree $2p+20$ in $A u$. The resulting flavour weight is $(61+2p,41,41)$. Every upper unitriangular $A$ fixes $u$. On a path replacing species $i$ by $j>i$ differentiates its monomial by $x_j\partial_{x_i}$, which is precisely this upper triangular substitution in the column of variables. The functional consequently vanishes on every lowered flavour vector. At this weight only the desired highest multiplicity can pair, even in the presence of other isotypic summands. This justifies the full-space use in EXCLUSIONS.md.

## Explicit native representatives

These instructions specify every summand of every member, including combinatorial factors. Use probe index $i=0,\ldots,10$, $t=i/12$, and
$v=((1+t^2)/(1-t^2),2t/(1-t^2),0)^t$. For each probe take

$$
 M_1(x)=\begin{pmatrix}x_1+x_2&x_3\\ x_3&x_1-x_2\end{pmatrix},\qquad
 M_3(x)=\tfrac12 M_1(v)(v^t Bx)^3,
 \qquad M_d=0\quad(d\ne1,3).
$$

For a symmetric monomial coefficient matrix $S$ at monomial $w$ form three possible directed paths. Their ordered endpoint colours $11,12,22$ have coefficients $S_{11}/2,S_{12},S_{22}/2$ respectively. The letters of $w$ are put in increasing flavour order along the path, with each field oriented forward. Consecutive fields are connected by the ordinary metric. These weights express $S w$ exactly in the three directions of [the coefficient pairing](CONGRUENCE.md).

* Sum over all **ordered** $D$-tuples of these paths with $N-4$ linear and five cubic paths, total flavour counts $(N-71,41,41)$, and exactly $D$ endpoints of each colour. With the paths in order, list start then end for each. Stably sort that list into colour one followed by colour two, giving lists $A,B'$ and permutation sign $\sigma$.
* Multiply their path coefficients by $\sigma/D!$. Use the actual determinant $[A\mid B']$ of metric pairings, with all ordinary edges inside the paths retained. Sum. This is a length-$L$ scalar trace identity in $N$ colours. Call the resulting sum $R_i$.
* For a registered member, take $\sum_{i=0}^{10} c_i R_i$ using its eleven exact **source_coefficients** in members.json. Take the flavour highest component at the specified weight. For example an explicit finite way to do so is to permute the $L$ scalar labels with the central symmetric-group character sum $\dim[\lambda]\sum_{\pi\in S_L}\chi_\lambda(\pi)\pi/L!$, with $\lambda=(N-71,41,41)$. This acts on label positions only. By Schur–Weyl duality the indicated weight of this component is highest. The detector already kills the complementary summands. It has identical value before and after this operation.
* Expand each determinant by signed matching. Write each closed colour cycle as a defining trace with one minus for each reversed skew edge. Use the least indexed occurrence on the cycle as start, traverse that field forwards and order cycles by their least occurrences. Apply [the ordered reversal primitive](../orthogonal_first_relation_20261212/PROOF.md) to the first odd-length trace. There is one because $L$ is odd. Drop terms with a length-one trace. The resulting $Y$-letter trace polynomial is the representative. Its stable derivative is exactly the designated projected combination of $R_i$ by telescoping. Its finite derivative vanishes.

To check the coefficient normalization, evaluation of each ordered tuple contributes the mixed derivative of $P_l$ on its directions. The two permutation signs cancel. Summing all tuples gives $D!P_l(M)$ before the division, by homogeneity. Omitted tuples make zero contribution by scalar weight and constant diagonal covariance. Indeed degree $D$ and total weight $D+10$ force five cubic paths when only degrees one and three are present. The division occurs only in the formula for the chosen representative and does not change any letter or differential normalization.

## Decisive pairing and family criterion

On the specified probes, $B=\operatorname{diag}(1,-1,-1)$, $\det B=1$, $\det C=2$, $q(u)=q(v)=1$. Computing the determinant gives $f=(v^t B x)^4$. With $s=v^t Bx$,

$$
 H=s^4-\frac67 q s^2+\frac3{35}q^2.
$$

The zonal harmonic of degree $l$ is $q^{l/2}P_l^{\rm Legendre}(s/\sqrt q)$, where the ordinary Legendre polynomial takes value one at 1. This follows by applying the Laplacian and using the Legendre equation. The expression for even $l$ is polynomial. Expand the fixed monic quartic on $q=1$ to the fifth power in these eleven polynomials. [The producer](channels.py) computes all eleven nonzero rational coefficients by leading-term subtraction. The exact matrix entry is twice that coefficient times the Legendre polynomial at $v_1$. Its determinant is nonzero by the Vandermonde on the distinct $v_1^2$. Inverting the full matrix, including the control, gives the source coefficients. Independently [the reviewer](check.py) forms the actual two by two matrices, differentiates the three-variable polynomials and removes traces in descending order. No Legendre routine or producer import is used to obtain the entries. The reviewer also recomputes the determinant, every inverse-column pairing, both endpoint parities, every cofactor permutation sign and all recorded pairwise identifications.

The conclusion concerns **simultaneous multiplicity**, not the number of values of a parameter. At every fixed set of physical data the fifth symmetric power supplies inequivalent traceless contraction types. The intrinsic splitting can be recovered before any choice of interpolation axes. On degree twenty, $q\Delta_q$ has eigenvalues $(20-l)(21+l)$, all distinct. Equivalently these are the inequivalent rotation tensors of ranks $l$ with Casimir $l(l+1)$. For a change of variables $x\mapsto A x$, the transformed quadratic form has matrix $A^t B A$. For any polynomial $w$, the chain rule gives
$$
\begin{aligned}
\Delta_{q\circ A}(w\circ A)
 &=\sum_{a,b}\big[A(A^t B A)^{-1}A^t\big]_{ab}(\partial_a\partial_b w)\circ A\\
 &=(\Delta_q w)\circ A .
\end{aligned}
$$
Thus this change intertwines the two operators. A common change of basis conjugates the operator with its spectral projectors. Neither operation exchanges eigenspaces of different eigenvalues. The eigenvalues label auxiliary tensors only and have no assigned physical spin. Projecting to them and taking the first-axis component produces eleven duals, of which ten were registered for counting. The probes are only an interpolation basis. Changing them cannot increase the number of independent tensors, and no auxiliary axis or polynomial coefficient is varied along a family. The same ten rows evaluate to the identity on the ten selected columns for each of the three dimensions. Varying $N$ changes only the prescribed $q(u)$ power and the number of linear paths. It never identifies two rows. No charge, rank, representative, polarization or basis subdivision contributes a second count. The [equivalence table](audit.json) accounts for all pairs. The construction is a lower bound. It makes no assertion that these are all primitive classes.

## Which formal obstructions remain

Every positive incoming order is excluded by zero dotted degrees. For an outgoing order $k$, the full charge and length are
$$
 (N-71-k,41-k,41-k;k,k),\qquad Y'=N+11-k .
$$
Their total Taylor degree equals $Y'$. Nonnegativity allows $1\le k\le41$. The following further exclusions hold conditional on reaching the page, using the same reflection covariance, formal page identities and quantum graviton completions as in [the terminal-target proof](../orthogonal_first_relation_20261212/PROOF.md#perturbative-decision).

* At every even $k$, $Y'$ is odd. A reflection-even invariant is a sum of trace products. At terminal degree all letters are first jets and supercommute modulo the second-jet boundaries. Reversal of a length-$m$ trace picks up $(-1)^m$ from transposing the skew matrices. The reversal sign of the odd coefficients cancels the sign for restoring their order by supercommutation. Hence an odd-length trace vanishes in the quotient. Every product of odd total length contains one. This kills all twenty even-order target spaces in this parity.
* For odd $k\ge11$, $Y'\le N$. Each surviving trace product has at most $N/2$ factors. Assigning distinct Cartan planes to its factors distinguishes the multisets of supermonomials of maximal trace count, successively down to the least count. Thus Cartan restriction is injective on these classical targets. The pagewise Cartan-image theorem forces zero induced image there, also on subsequent pages. This excludes another sixteen orders.

Only $k=1,3,5,7,9$ remain to test. The first target has length $N+10$, beyond this injectivity proof. The individual lift fields in members.json remain **unknown**. The order exclusions are common to all members and do not count as predictions.

## Replay

From this directory run

~~~sh
python3 -B replay.py
~~~

The standard-library replay copies only the two engines into a temporary directory, regenerates all thirty source formulas and the complete audit and compares each byte against the published outputs. The shared mathematical inputs are the native trace conventions, the path-presentation proof and the registered harmonic construction. This is an independent exact calculation of the decisive operation, not an external human review.
