# The full relative BPS algebra at a regular scalar

[Semisimple scalar collisions](../centralizer_20261222/README.md) · [Marked inputs](../so7_sp3_window_20261221/MOMENTS.md) · [Cartan restriction of state images](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) · [Two weak ends](../../guide/duality.md)

Consider the defining traces in $SO(2r+1),Sp(r)=USp(2r)$ at rank $r$, or $SU(N)$ with traceless matrices. Use the [ordered relative complex](../n4_d2_20261219/WARD.md), its associative graded-commutative marked cohomology product and the two current identities on the single traces. All assertions are formal, before truncation. Use finite sums of homogeneous state spaces with coefficients in the power series ring $\mathbb Q[[\hbar]]$ of the native loop parameter. State torsion means annihilation by a power of $\hbar$.

**Invert the discriminant of one scalar.** The full cohomology with its marked product then equals the Weyl-invariant supercommutative algebra of diagonal jets on this open set, extended over $\mathbb Q[[\hbar]]$. The map sends each marked single trace and its translations to the ordinary diagonal expression. It also works after adjoining $\hbar^{-1}$. Thus at every rank in the odd orthogonal and symplectic comparison the two algebras agree on the open set, including multiplication and Taylor operations. For $SU(N)$ the diagonal entries have zero sum in every jet. The argument leaves the locus of coincident eigenvalues and the physical map between couplings open.

Let $P$ be a polynomial in the polarized defining traces and their simultaneous Taylor translates. Write $\rho_C(P)$ for its ordinary evaluation on Cartan jets. Let $\Delta$ be the discriminant of the defining characteristic polynomial of the first scalar $\Phi=\phi^1(0)$. On cohomology use marked multiplication throughout. The polynomial $\Delta$ is evaluated in scalar traces by the same Newton identities on both sides of the restriction. For constant coefficients,
$$
\rho_C(P)=0
\quad\Longleftrightarrow\quad
\Delta^k P=0\ \text{in marked cohomology modulo state torsion for some } k\ge0 .
$$
In the forward direction the vanishing holds even before removing state torsion. The respective defining spectra of the orthogonal and symplectic pair are the same opposite pairs, with one additional zero for the odd orthogonal matrix. In either case the excluded divisors are a zero eigenvalue in a pair or equality of two squared eigenvalues. The Weyl group permutes the pairs and interchanges the two entries in each independently. For the eigenvalues $\lambda_i,-\lambda_i$ in plane $i$, the ordinary discriminants read
$$
\begin{aligned}
\Delta_{Sp(r)}
&=\prod_{\substack{1\le i\le r\\\mathrm{planes}}}4\lambda_i^2
  \prod_{\substack{1\le i<j\le r\\\mathrm{plane\ pairs}}}(\lambda_i^2-\lambda_j^2)^4,\\
\Delta_{SO(2r+1)}
&=\Delta_{Sp(r)}
  \prod_{\substack{1\le i\le r\\\mathrm{planes}}}\lambda_i^4.
\end{aligned}
$$
The squared difference in a single pair gives the factor $(2\lambda_i)^2$ in the discriminant. The extra zero adds the two squared differences with zero. On either side one may invert the product of the two polynomials expressed in even traces.

## Classical restriction on all states

Use $C$ for the odd generating field with constant ghost omitted and $Q_0$ for the classical differential. In this paragraph $\theta_1$ is the first odd Taylor coordinate. With the left derivative write
$$
C=C|_{\theta_1=0}+\theta_1\,\partial_{\theta_1} C .
$$
The two coefficients in $Q_0 C=C^2$ give
$$
Q_0(C|_{\theta_1=0})=(C|_{\theta_1=0})^2,\qquad
Q_0(\partial_{\theta_1} C)=[C|_{\theta_1=0},\partial_{\theta_1}C],\qquad Q_0\Phi=0.
$$
On inverting $\Delta$, diagonalize $\Phi$ with ordered eigenvalues. The only residual continuous group is the torus and the remaining finite action is the Weyl group. This is descent on the regular semisimple orbit, since the rank-one eigenlines give local diagonalizing frames, paired by the form when present. In the special linear case one frame vector can be rescaled to correct the determinant. One can compute after complexification and descend the rational trace identities by faithful scalar extension.

Fix the two dotted degrees and the two remaining flavour degrees. Filter by the number of letters other than $\Phi$, keeping terms with at least the indicated number. The sum of the four fixed degrees bounds this filtration. In its preserving part, at every positive transverse Taylor coefficient the first displayed equation gives zero. The second gives the corresponding coefficient of $[C|_{\theta_1=0},\Phi]$. On a root space of root $\alpha$ the multiplier is $-\alpha(\Phi)$, a unit. Pair the two coefficients there by the inverse multiplier in the opposite direction. Extending the pairing as an odd derivation, its anticommutator with the preserving differential counts the root letters. Divide by their number on each positive eigenspace. This is a contraction equivariant for the torus and the Weyl group. When reading coefficients of the two superfields one includes the Koszul sign of passing $Q_0$ through the same transverse monomial in both occurrences.

The remaining algebra is the full diagonal jet algebra with zero differential. Restriction to diagonal letters is a chain map and is already an isomorphism on the cohomology of the preserving part. Finite filtration gives the same assertion for $Q_0$. Taking torus invariants and then Weyl invariants is exact. Localization commutes with classical cohomology since $\Phi$ is closed and localization is flat. This proves the classical assertion without assuming that the commuting scheme is reduced.

## Two scalar directions

First take only $\phi^1,\phi^2$ at zero dots. Every positive marked correction and every positive differential needs all three flavours. Thus the multiplication here is ordinary. On the relative complex the split $Q_0$ of the letter with those two flavour slots imposes their matrix commutator. In particular every invariant in the commutator ideal is a boundary. Write the polynomial as a linear combination of the commutator entries, replace each selected entry by the corresponding two-slot letter and average the resulting primitive over the compact group.

After inverting $\Delta$ the first matrix has simple spectrum. Adjoin its ordered eigenvalues by splitting the monic characteristic polynomial successively. This is faithfully flat since at each stage one adjoins a root of a monic polynomial of positive degree. The projectors for the distinct roots split the defining module into rank-one summands. A commuting second matrix preserves each summand and acts on it by a scalar. In the two form-preserving cases the form pairs opposite summands. The eigenvalues of the second matrix there are opposite as well, and its eigenvalue at the possible unpaired zero is zero. This calculation works in the localized commuting **coordinate ring**, including nilpotents. Clearing denominators therefore gives a boundary for any two-direction trace identity valid on the diagonal.

Write $\partial_v$ for a polarized odd Taylor derivative, allowing exterior parameters on the even dotted derivatives. Put $X_v=\partial_v C$ at the common point and take $x$ to be the first flavour direction, so that $X_x=\Phi$. The [two linear Taylor operations](../so7_sp3_window_20261221/MOMENTS.md) act on single generators by the ordinary substitutions and on their marked products by derivations. Keeping $x$ fixed, apply flavour changes and the two forward substitutions to the second direction. This proves the cleared identities for $X_x,X_v$ with arbitrary dotted parameters. The assertion extends from independent flavour parts by polynomiality.

## Reconstructing the diagonal entries in the marked algebra

For $SO(2r+1)$ and $Sp(r)$ adjoin the $r$ ordered squared eigenvalues of $\Phi$ and then their square roots $\lambda_i$, one from each opposite pair. Work over the marked algebra localized at $\Delta$. The coefficients of the monic polynomial of squared eigenvalues are given by the ordinary Newton identities in the even traces. All $\lambda_i$ and all pairwise differences of squares are units, so the extension is also étale. Use the defining trace, with both signs retained. Solve for $\lambda_i(v)$ by
$$
\operatorname{Tr}\big(\Phi^{2m-1} X_v\big)=
2\sum_{\substack{1\le i\le r\\\mathrm{planes}}}
\lambda_i^{2m-1}\lambda_i(v),\qquad 1\le m\le r .
$$
Here the left hand side is the polarized single trace. The determinant is
$$
2^r\prod_{\substack{1\le i\le r\\\mathrm{planes}}}\lambda_i
\prod_{\substack{1\le i<j\le r\\\mathrm{plane\ pairs}}}(\lambda_j^2-\lambda_i^2).
$$
Thus $\lambda_i(x)=\lambda_i$ and $\lambda_i(v)$ is linear in $v$. For $SU(N)$ use all $N$ roots. Use the powers $0,\ldots,N-1$ on $\Phi$, one copy of each eigenvalue and the usual Vandermonde determinant. The equation with power zero is tracelessness.

For every allowed trace degree $m$ the two-direction identities give
$$
\operatorname{Tr}(X_v^m)=
\begin{cases}
2\displaystyle\sum_{\substack{1\le i\le r\\\mathrm{planes}}}\lambda_i(v)^m
 & \text{for even }m\text{ in the two form-preserving cases},\\[3pt]
\displaystyle\sum_{\substack{1\le i\le N\\\mathrm{defining\ weights}}}\lambda_i(v)^m
 & \text{for }SU(N).
\end{cases}
$$
Indeed the right sides after solving are invariant under the permutations and sign choices of the roots, with denominators supported on the discriminant. Clearing them gives exactly identities of the preceding section. Polarizing in $v$ supplies every symmetric single trace in any number of directions at once.

## All translated hooks

Use $T(v)$ for simultaneous Taylor translation. The ordinary flavour translation is the quadratic current with no moment. The [marked-edge identity](SHEAR.md#the-marked-edge) gives its derivation rule. Positive bracket corrections on a single graviton vanish by the [odd-difference count](../so7_sp3_window_20261221/MOMENTS.md#no-added-terms-on-single-generators) with the spectator omitted. Commuting with the forward substitution gives each dotted translation. These operations supercommute on the generated algebra since they do so on its single generators. They extend uniquely to the localization and the étale root extension, hence still supercommute there.

The hook identity gives $T(v)\operatorname{Tr}(X_v^m)=0$. Apply $T(v)$ to the reconstructed traces. In the form-preserving cases this yields
$$
0=4m\sum_{\substack{1\le i\le r\\\mathrm{planes}}}
\lambda_i(v)^{2m-1}T(v)\lambda_i(v),\qquad 1\le m\le r.
$$
Substitute $v=x+s w$ with a commuting parameter $s$ and arbitrary polarized direction $w$. The determinant at $s=0$ is a unit. Inverting as a power series in $s$ and taking the quadratic coefficient gives $T(w)\lambda_i(w)=0$. The unitary argument uses the equations at degrees one through $N$, including the trace-zero equation.

Consequently the $\lambda_i(v)$ and all their successive translates obey exactly the **required** slot symmetries of the diagonal jets. The derivative slots supercommute and the first two polarized odd directions alternate by the last identity. Equivalently all Taylor coefficients can be obtained by substituting these entries into the free diagonal jet algebra, with the same divided derivatives. Applying translations to the reconstruction gives this substitution on every single hook and hence on every product. Every polynomial vanishing on diagonal jets now vanishes in the faithfully flat extension. Descent and clearing a power of $\Delta$ prove the forward implication.

Conversely, if a constant polynomial is killed by a power of $\Delta$ modulo state torsion, its classical leading value after multiplication is a boundary or an incoming page image. [Both restrict to zero](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). The scalar discriminant multiplies injectively in the polynomial algebra of diagonal jets tensored with the exterior algebra of its odd entries. This proves the converse. In a fixed finite-dimensional input space one power suffices for a basis of the diagonal kernel. The same argument, clearing the lowest power of the loop parameter $\hbar$, gives the kernel after scalar localization for regular or Laurent coefficients.

## From traces to every state

Over the ordered roots, the reconstruction also expresses each diagonal jet in terms of the single traces, their translates, the ordered scalar eigenvalues and inverses of root factors. Indeed the displayed linear system gives the first derivatives and simultaneous translation produces every higher derivative. For a Weyl-invariant expression average the result over the Weyl group. Clearing a power of $\Delta$ first, the coefficients in the ordered eigenvalues become symmetric polynomials, in their squares for the signed permutations. Newton identities express these coefficients by the defining traces. Thus the localized diagonal algebra is generated by the stated inputs. At zero loop order the preceding classical restriction calculation then gives a stable representative for every localized classical class.

Let $F$ be a homogeneous regular cocycle for $\mathbf Q$, the ordered supercharge, with a coefficient $F_0$ at order zero. After multiplying by a sufficiently large power of $\Delta$, the classical assertion gives a polynomial $P$ in those inputs and an invariant primitive $H$ with
$$
\Delta^k F_0=P_0+Q_0H .
$$
Here $P_0$ is the ordinary product. All terms can be taken in the indicated native charges and length, with the primitive one letter shorter. The marked product lifts $P_0$ to a closed $P$. On cochains take a marked representative of multiplication by the scalar power. The [chain identity](SHEAR.md#the-marked-edge) and nilpotence give
$$
\Delta^k\star F-P-\mathbf QH=\hbar F_1,\qquad \mathbf Q F_1=0.
$$
The coefficient of the new cocycle at order zero has both its second and its third flavour counts lowered by one. More precisely a term at order $n$ relative to its initial charges subtracts $n$ from each flavour count and adds $n$ to each dotted count. This follows from the [native degrees of the charge and the marked edge](../so7_sp3_window_20261221/MOMENTS.md#consequence-for-a-vanishing-leading-product). Multiplication by any scalar discriminant power changes only the first flavour count at order zero. Thus after more steps than the smaller of the two other initial flavour counts every residual coefficient is zero. The argument uses finite powers of $\Delta$ even for a state with an arbitrary homogeneous correction. No completion in inverse discriminant powers is taken.

Apply this to a basis at each physical charge, splitting by the bare grades shifted by the powers of $\hbar$. There are finitely many possible bare grades at fixed level. Common overall series coefficients are then allowed by linearity. Every localized class is a marked expression. Its only relations are the ordinary diagonal identities by the two implications above, also coefficient by coefficient over the regular ring. In particular there is no localized state torsion.

## A global restriction and its support

There is a unique algebra map from full regular cohomology to the **polynomial** Weyl-invariant diagonal jets with the stated series coefficients that sends every marked input to its ordinary Cartan evaluation. This is an assertion about classes. Simply substituting commuting fields in an arbitrary quantum representative has not been used.

Indeed repeat the construction with the second scalar. Both maps agree after inverting both discriminants because the marked expressions generate there. Inside this common localization the intersection of the two diagonal algebras is the polynomial algebra of diagonal jets with Weyl invariance. To check it, first forget Weyl invariance. Use independent Cartan coordinates after the linear trace conditions and take coefficients in the exterior monomials of the odd jets. The two denominators are polynomials in disjoint sets of even variables. If a power of one divides a product of a power of the other with a polynomial, it divides that polynomial. This works over the power series coefficient ring and uses only finitely many variables in each expression. Restore invariance by uniqueness. The diagonal discriminant is injective under multiplication, so agreement after inverting it also proves uniqueness before localization.

The kernel consists exactly of the classes killed by some marked power of $\Delta$. The same holds with **any** nonzero scalar direction in place of the first by flavour covariance and uniqueness. Each element of the cokernel is also killed by some power for each direction, as a module over the marked inputs. The two powers need not be uniform. In particular the kernel and cokernel are zero on every open set where some scalar combination is regular.

On the diagonal scalar base this leaves only a locus of codimension three. For the three scalar matrices $\phi^1,\phi^2,\phi^3$, take commuting coefficients $u_1,u_2,u_3$. Failure of regularity for every linear combination says that the product over the root hyperplanes of powers of the linear forms
$$
u_1\alpha(\phi^1)+u_2\alpha(\phi^2)+u_3\alpha(\phi^3)
$$
vanishes identically as a polynomial in the coefficients. Over a field this requires a **single** root $\alpha$ with all three values zero. For $SU(N)$ two ordered eigenvalue triples coincide. For the two signed groups a triple vanishes or two triples agree up to a common sign. Each condition imposes three independent linear equations before the finite Weyl quotient. This describes the possible support over the diagonal base. It asserts neither that every collision has extra states nor that the global map is surjective.

## A test before localization

Suppose a fixed marked combination reduces to zero in regular cohomology modulo state torsion. Its Cartan restriction is zero. If it has been divided by $\hbar^n$ in that module, the result is still killed by a power of $\Delta$. Reducing again, its image on the final page must restrict to zero on the Cartan. Thus each possible change of a **constant** relation lands in the Cartan kernel of its entire target. This excludes a correction into a Cartan-injective space even when that space is nonempty.

For example at $SO(9)$ and $Sp(4)$ use $A=1,B=2,\ldots$ for the transposed row sizes and the subscripts for letter numbers. The only [allowed change](../so9_sp4_33_20261221/data/marked-shifts.csv) of a relation at $FEDA_{14}$ is at order two into $DCBBBA_{12}$. Both final dimensions there are six, with six independent [diagonal columns](../so9_sp4_33_20261221/data/comparison.csv). All 102 relations of $FEDA_{14}$ are therefore exact constant relations at both ends. The argument does not remove the [nonzero remainders](../so9_sp4_marked_20261221/REMAINDERS.md) landing in the Cartan kernel.
