# Orthogonal transfer at two letters beyond the defining dimension

The input to [the generator](so.py) is an even defining dimension $N$ of $SO(N)$ and a pivot index. Write $D=N+1$, $Y=N+2$, $L=N+3$, $r=N/2$. The search window is the entire list of dominant zero-dot flavour partitions $a\ge b\ge c\ge0$ with $a+b+c=L$, in descending lexicographic order. The level is $j=2L$. The machine charge is $(0,0,a,b,c)$. The native letters and signs are those of [the terminal trace complex](../orthogonal_first_relation_20261212/letters.json). All calculations are over the rationals. The algorithm screens every charge using the complete flag construction below. Failure of this screen at a charge does not assert vanishing of its whole cohomology.

## The finite-colour test

In this sector a source contains exactly one two-flavour exterior jet and $Y-1$ scalars. At length $L$ there are only scalars. A reflection-even finite cycle lifts to a stable trace polynomial by orthogonal invariant theory, since pairs of epsilon tensors expand into metric pairings. Its **stable** differential is a scalar trace identity in dimension $N$. Another lift changes this identity by the stable differential of a source identity.

We apply the [presentation by marked determinants](../orthogonal_multiplicity_20261212/SYZYGIES.md) and the [general path and cofactor lemma](../orthogonal_multiplicity_20261212/CONGRUENCE.md). Their hypotheses concern arbitrary numbers of ordinary pairings. Here an identity at $L$ has a $D$-row determinant of metric pairings with two more ordinary pairings. A source identity has the same determinant with one more ordinary pairing. The complete syzygy generators are the alternating two-column relations and differences of cofactor expansions with all further edges retained. Polarize the fields first and pass to species and skew slots by the corresponding characteristic-zero projections.

Use the three scalar markers $x=(x_1,x_2,x_3)^t$. A series $M$ of two-by-two matrices has zero constant term and $M(-x)^t=-M(x)$. Write $M_i$ for its degree-$i$ piece. A path of length $d$ and monomial $w$ with endpoint colours $u,v$ supplies direction
$$
 w(e_u e_v^t+(-1)^{d+1} e_v e_u^t).
$$
The test on a marked determinant is zero if a closed component is present. Otherwise it is the mixed derivative on its $D$ path directions of a polynomial $P(M)$, times the permutation sign from determinant order to ordered pairs of path endpoints, and one minus sign per backward skew field. Here determinant order lists all row endpoints followed by all column endpoints. The sufficient hypotheses of the lemma are coefficient homogeneity $D$, covariance by $\det(g)^D$ under constant $M\mapsto gMg^t$, and invariance under $M(x)\mapsto g(x)M(x)g(-x)^t$ for $g(0)=1$.

Indeed constant elementary transformations give the two-column relations. A positive-degree elementary transformation adds the same monomial to one path endpoint at a time with sign $(-1)^d$ at the far end for added degree $d$. In a Laplace expansion deleting row $i$ the endpoint movement contributes $(-1)^{|D+j-s|-1}$, where $j$ labels the column and $s$ the position of the other end of the removed path after deleting the row. The product with $(-1)^{i+j}$ has parity $i+D-s-1$, independent of $j$. The closed-loop summand is zero. This proves descent through the entire presentation by the cited lemma. Replacing the two-flavour jet by its commutator gives the same path monomial and traversal sign in both orders. Thus derivatives of all source identities are killed as well. We obtain a functional on the finite cycle space. Boundaries can be lifted as stable boundaries by surjectivity one length below. Stable specializations lift as closed words. Both are killed.

## One quartic and two intrinsic transverse components

Use the notation of [the path construction](../orthogonal_multiplicity_20261212/README.md). The rows of $C$ are the coefficients of $x_1,x_2,x_3$ in $M_1$, in entry order $11,12,22$. Define
$$
 q(x)=x^t Bx=\det M_1,\qquad
 f=\operatorname{Tr}(\operatorname{adj}(M_1)M_3)+\det M_2,
 \qquad \Delta_q=\sum_{ij}(B^{-1})_{ij}\partial_i\partial_j .
$$
Temporarily invert $\det B$. The harmonic quartic and its associated symmetric four-linear form are both denoted by $H$,
$$
 H=f-\frac{q}{14}\Delta_q f+\frac{q^2}{280}\Delta_q^2f.
$$
On a quadratic $u$ one has $\Delta_q(qu)=14u+q\Delta_q u$ and $\Delta_q q^2=20q$. Consequently $\Delta_q H=0$ and the contribution of $qu$ to $H$ is
$$
 qu-\frac{q}{14}(14u+q\Delta_q u)+\frac{q^2}{280}(20\Delta_q u)=0.
$$
For $g(0)=1$, the determinant of $M$ acquires a scalar factor $\det g(x)\det g(-x)$ with constant one and no linear term. It changes $f$ by just such a $qu$, leaving $M_1$ fixed.

Write $q_{ij}=B_{ij}$, $\delta=q_{11}q_{22}-q_{12}^2$, $A=e_1$ and $W=q_{11}e_2-q_{12}e_1$. Then $A^t B W=0$ and $q(W)=q_{11}\delta$. The two components at odd transverse degree are
$$
 T_1=H(A,A,A,W),\qquad
 T_3=H(A,W,W,W)+\frac34\delta H(A,A,A,W).
$$
To see the distinction, restrict to the plane orthogonal to $A$. For a vector $w$ in this plane the plane Laplacian on $H(A,w,w,w)$ gives $-6H(A,A,A,w)/q(A)$ by the full trace equation. The same Laplacian on $q(w)H(A,A,A,w)$ gives $8H(A,A,A,w)$. This proves the cubic correction shown above by specialization $w=W$. The plane is used on the dense open set where $q(A)\det B\ne0$. The resulting two displayed expressions need no inverse of $q(A)$.

These are different transverse traceless types at a **fixed** common highest flag. Over the complex numbers the plane rotation torus has absolute weights one and three on harmonic linear and cubic forms. The negatives of the squared infinitesimal rotation operators have eigenvalues $1$ and $9$. Equivalently the two types are the trace and traceless parts of one transverse cubic, split by the metric and its inverse. Changing the entire flag and quadratic form together conjugates its stabilizer and transports both projectors. Reversing the orientation can only negate a torus weight. This distinction survives a change of basis and does not label an extra physical spin.

## Search equations

The generator searches the multidegrees of
$$
 P_m=\det C\,(\det B)^s\,\delta^h\,q_{11}^{i}\,T_m.
$$
For $m$ transverse slots in one quartic there are $4-m$ copies of $A$ and $m$ copies of $W$. The degree in coefficient variables of the quartic is two. Each $W$ contributes two more. Harmonic trace corrections have the same degrees. With $s\ge2$, the determinant power clears the at most two inverse matrices in $H$. Positive-mode covariance follows from the preceding computation. For constant $g$, the entries of $C$ transform by the symmetric square, giving $\det(g)^3$ on $\det C$. The quantities $q,f$ acquire $\det(g)^2$, the Laplacian its inverse, and $W$ the same factor as $q$. Thus the degree and determinant exponent both equal
$$
 3+6s+4h+2i+2+2m=D.
$$
The total scalar degree is $D+2$: one quartic term in the determinant has four labels in place of two.

For upper triangular $U$ acting by $x\mapsto Ux$, the quadratic form changes by $B\mapsto U^t B U$. The chain rule transports the harmonic projection. If $U$ has diagonal $u_1,u_2,u_3$, then $U A=u_1 A$ and
$$
 U\big((U^tBU)_{11} e_2-(U^tBU)_{12}e_1\big)
 =u_1^2u_2(q_{11}e_2-q_{12}e_1).
$$
The leading minors have factors $u_1^2,(u_1u_2)^2,(u_1u_2u_3)^2$ and $\det C$ has factor $u_1u_2u_3$. Therefore
$$
 a=5+m+2s+2h+2i,\qquad b=1+m+2s+2h,\qquad c=1+2s .
$$
The test is fixed by the upper unitriangular action. On path monomials, changing species $i$ to $j>i$ differentiates by $x_j\partial_{x_i}$, the corresponding upper substitution. Thus the test kills lowerings into the given weight. It selects the actual highest multiplicity, including when the same torus weight occurs in other summands.

Screen the whole window for $a,b$ even, $c$ odd, $c>5$, $a-c>18$. At every such weight test **all** $m=0,1,2,3,4$. The equations require $2i=a-b-4$, $2h=b-c-m$, $2s=c-1$. Require integral nonnegative powers and $s\ge2$. Parity leaves only $m=1,3$. When both occur, their minor powers differ by one, so both have exactly the same coefficient degree and flavour highest weight. The generator keeps the first pair of simultaneous independent pivots and continues the scan. The independent reviewer builds the full weight table in reverse from the coefficient degree, checks the ordered screen digest and identifies the same first pivot. The screen gives one quotient multiplicity calculation per group. Varying the charge, rank or flag never supplies extra labels.

## Native finite sum and exact pairing

For each nonnegative cubic exponent triple $\alpha$ with $|\alpha|=3$, in descending lexicographic order, use the probe
$$
 M_1=\begin{pmatrix}x_1+x_2&x_3\\ x_3&x_1-x_2\end{pmatrix},
 \qquad M_3=\tfrac12 I_2 x^\alpha,
 \qquad M_d=0\quad(d\ne1,3).
$$
It gives $B=\operatorname{diag}(1,-1,-1)$, $\det C=2$, $\delta=-1$, $W=e_2$ and $f=x_1 x^\alpha$. The producer expands all ordered derivative strings in $q^k\Delta_q^k f$. The restriction coefficient of $x_1^{4-m}x_2^m$ must be divided by $\binom4m$ for the symmetric multilinear evaluation. Keep the first two independent columns in the resulting two-row array. The source is the selected column of its exact inverse applied to the following two path sums.

1. For a symmetric coefficient matrix $S$ of a monomial, take paths of endpoint colours $11,12,22$ with respective weights $S_{11}/2,S_{12},S_{22}/2$. Order the scalar labels increasingly along each path, orient skew fields forward and pair successive fields by the ordinary metric. This realizes the exact direction $S$.
2. Sum all ordered $D$-tuples of $N$ linear and one cubic path, with flavour counts $(a,b,c)$ and $D$ endpoints of each colour. Stable-sort their successive start/end list into row then column colours. Multiply by the sorting sign, all path weights and $1/D!$. Use the determinant of metric pairings between these two sorted lists, retaining the ordinary edges. This is a length-$L$ scalar identity in $N$ colours.
3. Combine the two sums with the rational inverse column stored in the certificate. Project to the chosen flavour partition on the $L$ labels by the central Young projector $\dim[\lambda]\sum_{\pi\in S_L}\chi_\lambda(\pi)\pi/L!$ with $\lambda=(a,b,c)$. At the selected weight this is the highest space. The preceding detector is unchanged by this projection.
4. Expand signed determinant matchings. Read each cycle from its least indexed field forwards, assigning a minus sign per backward field and sorting trace factors by first field. Drop singleton traces. Choose the first odd-length trace, which exists because $L$ is odd. Reverse by moving the first letter to the end, then the first of the shorter prefix to that prefix's end, and continue. Before each adjacent swap add half the word with the pair merged into its two-flavour exterior jet with the sign of its order, zero on equal labels. Its native differential is half the difference before and after swapping. The total telescopes to half the original minus half the reversed word. Skew reversal at odd length is minus one. This gives the full original identity as a stable derivative and zero in finite colours. The reversal prescription commutes with linear substitutions on the uncombined tensor terms.

On each ordered tuple the two permutation signs cancel in the evaluation. Homogeneity gives $D!P_m(M)$ before division. Terms with other degrees, species counts or endpoint counts have zero mixed derivative by the three covariance tests. This proves the full pairing, including its normalization on actual defining traces. The independent [reviewer](so_review.py) multiplies the probe matrices, extracts the quartic from their determinant and removes its quadratic multiple. On the transverse plane the cubic harmonic coefficient is obtained by subtracting the $y z^2$ coefficient from the $y^3$ coefficient and dividing by four. There is another factor of four from polarization in the axial variable. This gives a separate test of the transverse trace subtraction. The reviewer verifies the joint matrix and determinant, the requested inverse column against both rows, every generator direction and the cofactor permutation signs. The second pivot is selected against the first simultaneously, so the tests remain nonzero modulo the other line.

## Primitive and novelty comparison

Use the [frozen public inventory](../orthogonal_first_relation_20261212/NOVELTY.md) and the [joint lower-space arguments](../orthogonal_multiplicity_20261212/EXCLUSIONS.md). The following bounds specialize them to this excess. Reflection and flavour projections commute with the differential. All exclusions act together on the full projected domain.

* For two reflection-even factors one is entirely scalar. Its nonempty closed trace component persists on the derivative of the other factor's lifted finite identity. The path detector kills it. Two reflection-odd factors need one epsilon each after reducing pairs of epsilons. In factor $i$ of length $N/2+e_i$ the paths of length greater than one and all loops contain at most $2e_i$ fields. Here $e_1+e_2=2$. The remaining scalar singleton paths are symmetric in each epsilon, producing at most two rows by Pieri. The exceptional scalar slots give at most four more boxes. The exterior jet adds a vertical domino, at most one box to the third row. This bounds that row by five before any closure test. Grouping into two factors covers every proper product.
* Dotted positive generators and spacetime translations cannot reach zero dots. A final exterior translation requires a degree-$Y$ parent at length $Y$, entirely scalar. Its even part lifts as a stable cycle. The relative translation commutes with the differential on traces, the commutator being an inner gauge variation. An odd parent stays odd. Linear flavour lowerings are removed by the highest projection, and the zero-dot part of a linear covariant Taylor diagram contains just its transposed flavour diagram.
* Fixed orthogonal examples through defining dimension 26 and the low-rank isomorphisms do not reach the admitted group range. Reflection acts trivially on the chosen sector. The first-relation and fifth-quartic families have length $N$ and $N+10$ respectively. The earlier $2p$ family requires $N<p+5$. The mixed $2k$ families have $N=k+3,k+4$. The uniform third family has length $2N-8$. None have this length in the admitted range. For the older general marker families allow even the larger range $p-r'\ge3$, $N<p+2r'+3$ with marker order $r'$. Equality $2p+r'=N+3$ forces $p-r'<6$. The zero-dot highest diagram contains the marker rectangle $(r',r',r')$ by branching, with just $2(p-r')\le10$ more boxes. Its spread cannot exceed ten. The selected spread is greater than eighteen. Stable classes, prior products and positive descendants are already killed.
* At common $N$ and the same partition the inverse-column test on the quotient has the identity pairing. The physical flavour action is on the common irreducible factor and acts trivially on multiplicities. The auxiliary axial types have distinct invariant absolute weights even after simultaneous flag transport. They coexist at each admitted rank where the screen succeeds, so changing rank parameters cannot exchange them. The same type at any two ranks is counted only once. Neither a different interpolation basis nor a different trace primitive changes the pairing. These arguments compare to the frozen project inventory and do not claim literature priority.

## Exhaustive formal lift

Assume the same formal quantum master equation, reflection and flavour covariance, multiplicative page and derivation laws, closed graviton completions and [pagewise Cartan-image theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md) as in the [first-relation decision](../orthogonal_first_relation_20261212/PROOF.md). A positive incoming order requires negative dotted charges. The outgoing order $k$ has highest flavour $(a-k,b-k,c-k)$, dotted degrees $(k,k)$ and length $N+3-k$. The induced maps preserve the two nonabelian highest types under the charge shifts. Total degree equals length, so each possible obstruction lies in the first-jet terminal quotient. Orders beyond $c$ are excluded. For all even positive orders the length is odd and the reflection-even terminal quotient vanishes by supercommutation and skew reversal. For odd orders $k\ge3$ the length is at most $N$. Trace count is at most $r$, and maximal occupied Cartan-plane count separates all trace monomial multisets. Hence restriction is injective there.

The **first** outgoing order needs an extra argument. Its length is $N+2=2r+2$. Work first in the formal supercommuting trace algebra, before quotient by finite-colour identities. The native second-jet boundaries impose the adjacent supercommutators and odd squares. All nonzero trace factors are even in length. They are labelled by supermonomials in three even scalar letters and two odd dotted letters. An odd trace factor in the sense of coefficient parity cannot repeat in a nonzero multiset. Each restriction is a nonzero scalar times the sum of that supermonomial over the $r$ Cartan planes. Among products of at most $r$ factors, the terms of maximal occupied-plane count distinguish different multisets. The coefficient of a fixed orbit representative is nonzero, with factorials from repeated even factors. Descending in trace count proves injectivity on this subspace.

It follows that projecting the **kernel** of formal Cartan restriction to its top trace count $r+1$ is injective. At that count all traces are quadratic. With $V$ the first-jet alphabet of dimension $3|2$, the top space is the super version of $\operatorname{Sym}^{r+1}(\operatorname{Sym}^2 V)$. The symmetric-pair matching module has only even-row diagrams, once each, by the ordinary symmetric-matrix character identity on polarized slots. Tensoring over the symmetric group with the graded tensor power implements the super version, preserving this list before specialization. For the scalar highest diagram $\mu=(a-1,b-1,c-1)$ with parity $(1,1,0)$ modulo two, there are just two dotted boxes left. By restriction to the scalar and dotted alphabets a contributing even-row diagram must contain $\mu$. The two boxes must repair the two odd rows, so a fourth row is impossible. The only possible shape is $(a,b,c-1)$. The reviewer enumerates all placements, even allowing more than the horizontal strip required by the dotted singlet. This step depends on the mixed row parity.

Every top component on at most three rows is already the leading part of a genuine finite identity. Use the [polarized auxiliary Pfaffian](../orthogonal_first_relation_20261212/PROOF.md) in defining dimension $N+1$ at degree $N+2$. It vanishes in that dimension and hence in dimension $N$ by setting the extra row and column to zero. The normalized series is the exponential of half the trace logarithm for $1+t\sum_i U_i\otimes\phi^i$, with traceless two-by-two markers $U_i$. At maximal trace count the entire contribution equals
$$
 \frac{1}{(r+1)!}
 \left(-\frac14\sum_{i,j}\operatorname{Tr}_2(U_iU_j)\operatorname{Tr}(\phi^i\phi^j)\right)^{r+1}.
$$
For three ordinary scalar variables the marker Gram matrix ranges over a dense set of all symmetric three-by-three matrices by nondegeneracy of the trace form. The displayed powers therefore span every polynomial of degree $r+1$ on the quadratic traces, by polarization. On multilinear slots the leading images form a symmetric-group submodule. The preceding three-variable test forces that submodule to contain each full irreducible with at most three rows, since each survives in three dimensions and the matching module is multiplicity free. Characteristic-zero polarization is exact. Passing to the graded alphabet by signed permutations of slots therefore supplies every required super component from the same multilinear identities, with the Koszul signs. This uses no Pfaffian of a matrix with noncommuting coefficients.

For any formal element in the Cartan kernel of the specified highest type, choose such an identity with the same top projection and project it to that type. Their difference still restricts to zero and has at most $r$ factors. It vanishes by the occupied-plane argument. Thus the entire kernel in this type is killed by finite identities. Cartan restriction on the finite classical target is injective.

On each allowed target a positive induced image restricts to zero by the assumed theorem. Inductively the targets on later pages are subspaces of these classical targets since every earlier incoming image there has vanished. Therefore all the allowed induced obstructions vanish, including the contributions of lower corrections. With no incoming orders and the finite cutoff this proves formal all-order survival of each detected line in the stated relative complex. It makes no assertion about unprotected spectral shifts, untwisting or instanton amplitudes.
