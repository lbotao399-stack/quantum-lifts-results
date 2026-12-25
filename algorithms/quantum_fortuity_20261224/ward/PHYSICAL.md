# From short inputs to four surviving states

[Operators](OPERATORS.md) · [Current inputs](CURRENT.md) · [Ranks and projections](CHECKS.md) · [Index](../INDEX.md) · [Finite gauging](../discrete/PHYSICAL.md)

## Survival at four colours

Take a unitary weak superconformal branch of the sum-of-cubes theory. The gap is $E-2J_L+3r/2$, with $r$ the superconformal $R$-charge. Use the [weak spectral hypotheses](../INDEX.md#physical-inputs) in the finite set of charge windows below. Require the protected index and the nonanomalous supersymmetry and flavour Ward identities. Use the tree charge and its radial adjoint on all approaching states, a nonsingular weak metric, and continuity of translations and separated matrix elements, including first descendants, in the free frame. The separated integrals are at fixed positive radii. Assume the corresponding free limits on compact separated surfaces. No other states may enter the windows from outside the free spectrum.

After division by the leading coupling the positive part of the tree anticommutator is separated from zero. The smaller spectral subspace tends to tree cohomology, represented by its harmonic subspace. The supercharge $Q=Q_-$ and the bound-preserving translations commute with the gap and preserve this construction on the relevant blocks. A closed vector in the complementary positive subspace is exact by applying the radial adjoint times the inverse anticommutator. This is the finite-dimensional [spectral projection argument](../../su3_primary_20261220/WARD.md#the-finite-mixing-equations). We allow arbitrary further pairing on the smaller subspace.

Write $j=2(E+J_L)$ and $t=2J_L$ for the limiting level and spin label. Use charge conjugation $\mathsf C$ and the exchange of $Y,Z$ with eigenvalue $h$. In the following table keep right spin zero and eigenvalue one of $\operatorname{diag}(1,\omega,\omega^{-1})$ on the scalars, with inverse action on duals and $\omega$ a primitive cube root. This condition is invariant under the exchange.

| $j$ | $\mathsf C$ | $h$ | Tree primary multiplicities by $t$ | Signed primary index | Leading span |
|---:|---:|---:|---|---:|---|
| 4 | $+$ | $+$ | $t=0$ twice | 2 | $\operatorname{Tr}(X^2),\operatorname{Tr}(YZ)$ |
| 8 | $-$ | $-$ | $t=1$ once | $-1$ | odd part of $W$ |
| 10 | $+$ | $-$ | $t=1$ three times | $-3$ | $V_{YZ},K_{YZ},D$ |
| 10 | $-$ | $+$ | $t=2$ once | 1 | $U_X$ |

[The calculation](low.py) compares the split quotient with the independent [permutation character sum](../INDEX.md#counting-the-colour-invariants). The primary subtraction uses the two translations $\partial_{+\dot\pm}$, including the commuting-derivative add-back. In the last line the raw index vanishes. The sole opposite-statistics vector is a translation of the level-seven right doublet. The actual derivative has rank one in tree cohomology. The signed primary index is therefore $0-(-1)+0=1$. The four unsigned tree ceilings equal the absolute primary indices. Each input class is the limiting class of an exact BPS state, with mixing within each span allowed.

Use tree cohomology representatives in these statements. A literal polynomial in the table can differ from the harmonic representative by a tree boundary. Add the divided charge applied to a continuing primitive in the **full** weak window. This is a closed representative with the desired free limit. Such a replacement is legitimate for the following separated operations.

### Two separated insertions

For a closed local operator $V$ let $V^{(1)}$ be its antiholomorphic one-form descendant with $QV^{(1)}=\bar\partial V$. This follows on singlets from $\{Q_-,\bar Q_{\dot\alpha}\}=2\partial_{-\dot\alpha}$. Write $\Omega=2\,dx^{+\dot+}\wedge dx^{+\dot-}$ for the holomorphic volume form. For a closed insertion $U$ at the centre,
$$
 Q\int_{S^3}\Omega\wedge V^{(1)}\,U(0)
 =\int_{S^3}d\big(\Omega V\big)\,U(0)=0.
$$
The sphere encloses the second insertion without meeting it. Replacing $V$ by an exact input gives an exact result since the extra total derivative integrates to zero. Replacing $U$ by an exact input works by the graded Ward identity. Plain separated multiplication of two closed insertions is also closed. Project onto the indicated angular weights and the small spectral subspace. The angular projectors use $J_L$ weight and right spin, so their images of closed vectors are closed.

The zero-derivative free term of the integral contracts a scalar with its trace dual. With the free matter propagator $[P_{0,\infty}]_\Omega$ and normalized contact distribution $[K_0]_\Omega$, the identity $\bar\partial[P_{0,\infty}]_\Omega=[K_0]_\Omega$ gives flux one after the common Wick coefficient is stripped. The relative minus sign of the two cuts follows by moving the one-form through the odd dual. Equivalently the odd canonical bracket differentiates a scalar by its dual and a dual by minus its scalar for an odd first input. Closed zero-form scalars and dual fermions have no further free separated contractions among themselves. No term with extra Taylor derivatives can pair at the selected free energy. The untwisted formulation needs just this free descendant residue, obtainable by contracting the conjugate fermion or the derivative of the conjugate scalar with its free propagator. No equality of interacting products with bare words is needed.

A contraction removes a scalar and a dual. Its shifts relative to the sum are $(-5/2,-1/2,+1)$ in $(E,J_L,r)$. In particular,
$$
 (9/2,1/2,-7/3)+(4,1,-4/3)+(-5/2,-1/2,1)
 =(6,1,-8/3).
$$
This produces the intermediate level-14 class. At $j=14,\mathsf C=-1$ neither exchange sector has any tree state of $t=3$ at these right and flavour weights. The inner residues can all be rotated to these weights. Thus there is no incoming map to $t=2$ on the small subspace. Taking the harmonic projection of a closed intermediate and, when needed, adding an exact representative gives a closed insertion for the next operation. The second integral gives $(8,1,-4)$, as does multiplying the intermediate by a scalar bilinear.

### Why these outputs cannot be exact

At $j=18$ keep the flavour singlet under permutations and determinant-one cube-root phases, with $\mathsf C=-1$. In perturbation theory the neutral phases are $(0,0,0),(1,1,1),(2,2,2)$. The **entire** small incoming space at $t=3$ is translated. Its three tree multiplicities are $2,2,0$ and the [actual derivative columns](CHECKS.md#all-possible-leading-rows) have those ranks. The nonzero minors persist. Since $Q$ commutes with translations, every incoming boundary in this subspace is a translation at finite coupling too.

For clarity, the rank of the translation span in the output cannot jump upwards in this argument. At the free end the [two-translation modules](../INDEX.md#removing-spacetime-translations) have no relations beyond commuting derivatives in the window. Take a basis of parents modulo derivatives in each small block, lift it as vectors of the small subspaces and take all **symmetric** derivatives of these lifts. At zero these vectors form bases, and the minors stay nonzero nearby. By counting the same small dimensions and commuting the derivatives, the lifted lists are still bases and the derivative sublists exhaust the translated spans. The vacuum is omitted. Equivalently one may include this translation property in the spectral hypotheses.

The four outputs [written explicitly here](OPERATORS.md) are closed with independent undotted leading classes modulo tree boundaries and translations. Their joint minor stays nonzero in the small subspace modulo translations. This proves the physical survival and independence of their conformal-primary projections. Opposite-statistics primaries do exist at $t=1$, so their protection uses the separated construction. This step uses no higher current or rank comparison.

## Exclusion of higher-colour ancestors

We give the extra physical inputs separately.

* At a sufficiently large finite $SU(N)$ take the same weak spectral description with [the specified current inputs](CURRENT.md). Assume the divided physical action in the local frame has the indicated expansion through order two with a remainder $o(g_{\rm YM}^2)$ on the finite window. The argument permits terms smaller than every power.
* Use a same-charge comparison on a subspace of the higher-colour BPS space, inducing a map modulo translations. Require the parent symmetry projections to be preserved. In the weak limit on **normalized** vectors require the tree map to be [trace transport](../TRACE.md#a-failure-of-naive-deletion) followed by evaluation and reduction modulo finite translations. Thus a word with $k$ traces is weighted by $(N/4)^k$ before evaluation. The condition is uniform for bounded states in this finite space. The condition includes cancellations on the whole linear span under comparison. In particular, this is an extra input if one wants to use arbitrary physical states at a fixed larger rank.

One can instead test regular universal cochain families as in [the formal definition](../TRACE.md). In this version specialize in colour before imposing the identities. Use that the universal current and boundaries at the specialized parameter exist in the complete trace space. The following leading obstruction then takes place directly there.

### Necessary equations for a limiting ancestor

Take a convergent subsequence of unit higher-colour primary vectors. Their limits are nonzero in tree cohomology by the charge, its adjoint and metric. Write $v_p(g_{\rm YM})$ for the components of a closed representative with $p$ dots of each sign. Drop the argument on their limits. The [tree calculation](CHECKS.md#all-possible-leading-rows) has no cohomology in rows 2 or 3. Subtract a bounded divided-charge boundary to arrange $v_2=v_3=0$ at the limit.

The split $D_0$ preserves the row and the first coefficient $c_1D_1$ advances it by one. Projection of the closed equations modulo the split forces $[D_1v_0]=[D_1v_1]=0$. To obtain the next constraint fix a linear inverse of $D_0$ on its image, extended linearly to the ambient row. Denote it by $H$. The row-one equation gives
$$
 HD_0v_1(g_{\rm YM})=
 -g_{\rm YM}\frac{c_1}{c_0}HD_1v_0(g_{\rm YM})+O(g_{\rm YM}^2).
$$
The remainder of $v_1(g_{\rm YM})$ is in $\ker D_0$ exactly. In row two divide by $g_{\rm YM}^2$ after passing modulo $\operatorname{im}D_0+D_1\ker D_0$. The unknown second action of shift zero tends to zero on $v_2(g_{\rm YM})$. The second action of shift two on $v_0$ vanishes by the active-letter bound. Hence
$$
 -\frac{c_1^2}{c_0}[D_1 H D_1 v_0]=0 .
$$
This derivation allows an arbitrary kernel component at every coupling and does not assume analytic eigenvectors. For a specialized Laurent family one can subtract boundaries order by order whenever the leading term is a tree boundary, until its first nonzero tree class. If this never occurs the family is exact by completeness. A nonzero leading class then obeys the same necessary equations. The [weighted calculation](CHECKS.md#variation-of-colour) shows that the necessary equations after transport give exactly the indicated subspaces before four-colour identities.

Evaluation is injective **even modulo finite translations** on the direct sum of all allowed tree spaces, of total dimension $3+2+7+2+3=17$. The four leading outputs have joint rank four beyond that sum. This concerns all three phases at once. Independent rephasing of each matter field need only hold for the perturbative coefficients. The exact symmetry used in taking limits allows the three phases to mix.

Suppose a linear combination of the four physical outputs with coefficient norm one were in the comparison image at arbitrarily small coupling. Normalize the **entire** higher-colour preimage if its norm is unbounded. Along a subsequence its nonzero tree limit would evaluate to zero modulo translations, contrary to injectivity. Bounded preimages would give a leading relation among the four outputs modulo the evaluated space, contrary to the joint rank. This proves the exclusion for all sufficiently weak nonzero couplings under the two inputs. It also explains why a test of four individual continuations alone would not rule out singular combinations.

For $x$ a tree and first-order **leading ancestor test** succeeds. The first unavoidable failure in that test is at second order. This statement compares the constant class with freely adjustable corrections, without asserting that the finite representative and ancestor can have identical first coefficients.

## After finite gauging

Use the [anomaly and product calculation](../discrete/PHYSICAL.md#the-finite-symmetries) for the common cube-root phase and the exchange of $X,Y$. They generate a cyclic group of order six on the colour family $3\nmid N$. For local operators without attached defects on the linking sphere the invariant projection is exact. Construct the four states in the parent and then take their invariant projections. The charged factors need not be local operators of the gauged theory. For the rank test use a comparison respecting the invariant parent projections, in particular projection to the full parent flavour singlet.

At the selected bosonic charges the only possible [proper invariant product channel](../discrete/PHYSICAL.md#the-lower-operators) has factors of levels nine and nine. The two primary spaces of dimensions eleven and one persist at both ranks by index saturation. Their eleven products have independent limits modulo translations. Suppose the comparison covers these factors and their products multiplicatively, with the usual translation action. Then the entire physical product span here lies in the rank image. Removing it leaves the four directions independent. In particular $x$ is a primitive fortuitous direction with an explicit second obstruction. In the connected parent the separated additive products in its definition are allowed. There $x$ is decomposable for that product.

No result here excludes a dependence on the choice of rank family, arbitrary changes to a nonregular comparison, or changes elsewhere on the conformal manifold.
