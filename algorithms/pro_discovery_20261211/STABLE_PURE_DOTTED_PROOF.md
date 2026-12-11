# Uniform stable pure-dotted cohomology

This is a general preparatory proof over the rational numbers. It uses no
finite-colour target character, target representative, sampled rank, or
target-dependent computation. It concerns the classical differential in the
repository's relative trace complex.

The earlier `su4-pure-stable.json` receipt resolves only the finite collection
of subcharges of `(6,6)` that its script enumerates. That calculation alone
does **not** prove a theorem at every dotted charge. A later public argument
in the census README, section **Stable colour and the proper-product
quotient**, identifies the polarized connected complex with the cellular
cochains of a torus. The proof below supplies a separate direct argument for
the two even dotted directions, including the augmentation and sign issues.
It does not use a Taylor-component idempotent.

## Native complex and its cyclic dual

Use the divided-jet normalization of `pure_dotted_stable.py`. A relative
pure-dotted letter has a nonnegative pair of dotted degrees, with their sum
positive. Every such letter is odd. A connected trace of length `Y` is a
cyclic word in these letters. Moving its first letter to its last position
has sign `(-1)^(Y-1)`. The classical differential replaces the letter in
position `k`, numbered from zero, by every ordered decomposition of its
dotted degrees into two nonzero pairs. Each replacement has coefficient
`(-1)^k`. These are exactly `canonical` and `differential` in the published
script; its native comparison calls the original `Q_word`.

Consider the ordinary commutative polynomial ring in the two dotted
variables, over the rational numbers, and its augmentation ideal of
polynomials with zero constant term. Pair each divided-jet label with the
monomial having the same pair of exponents. On words of length `Y`, extend
this to the **signed cyclic-orbit pairing**: sum the ordinary Kronecker
pairing over all `Y` cyclic rotations of the second word, with rotation
sign `(-1)^(k*(Y-1))`.

The pairing descends to signed cyclic words on each side. A word with an
odd-sign stabilizer vanishes on both sides. On every remaining cyclic-orbit
basis element its diagonal pairing is its positive stabilizer order. It is
therefore nondegenerate over the rationals. This is a bilinear pairing; no
operator selecting a subspace is applied to the native complex.

The cyclic-chain boundary multiplies each successive pair of monomials,
with alternating signs, including the last-first pair. On a word with
`Y+1` entries its formula is

\[
\begin{aligned}
b(a_0,\ldots,a_Y)
&=\sum_{k=0}^{Y-1}(-1)^k
 (a_0,\ldots,a_ka_{k+1},\ldots,a_Y)\\
&\quad+(-1)^Y(a_Ya_0,a_1,\ldots,a_{Y-1}).
\end{aligned}
\]

Here the entries `a_0,...,a_Y` denote monomials of positive total degree,
and `b` is this chain boundary. Multiplication of monomials adds their
dotted degrees with coefficient one. The native splitting and this
boundary are adjoint for the cyclic-orbit pairing. To verify the equality,
mark the merged edge in a cyclic monomial word. Cutting that marked edge
gives exactly the ordered split in the trace word. The alternating edge
orientation is the native sign `(-1)^k`; moving the cut through the cyclic
end gives the last-first term above. The orbit pairing counts every
possible cut, including all stabilizer repetitions. Thus no extra length
factor is suppressed.

For each fixed dotted bidegree the complexes are finite dimensional, so
their duality identifies native connected cohomology at length `Y` with
the dual of cyclic homology in chain degree `Y-1` of the augmentation ideal.

## Augmentation and tracelessness

The required cyclic-homology result applies to this augmentation ideal;
it is not an assumption that the ideal is unital or has acyclic bar
homology. Loday and Quillen, **Cyclic homology and the Lie algebra homology
of matrices**, *Commentarii Mathematici Helvetici* **59** (1984), 565–591,
[Proposition 4.2, pages 579–580, and Proposition 4.4, pages 580–581](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/loday-quillen.pdf),
identify the signed cyclic complex of the augmentation ideal with the
reduced cyclic homology of the augmented polynomial ring.

Their Theorem 2.9, pages 574–575, computes the cyclic homology of a smooth
commutative algebra in characteristic zero by differential forms and
algebraic de Rham cohomology. Positive dotted weights have no contribution
from the ground-field summand, so reduced and unreduced cyclic homology
coincide at every weight used here.

The length-one chain is a direct summand of this particular complex:
the boundary from length two is `a_0*a_1-a_1*a_0=0`, since the polynomial
ring is commutative. Equivalently, native splitting on a length-one cyclic
trace cancels its two ordered terms. Tracelessness therefore removes only
chain degree zero, namely the reduced cyclic homology in degree zero.
It does not remove or create any connected cohomology at length at least
two.

## Differential-form calculation at every dotted weight

The differential-form grading includes the degree of each differential:
`dz_plus` has weight `(1,0)` and `dz_minus` has weight `(0,1)`.
At positive bidegree `(a,b)`, the space of polynomial one-forms has dimension

\[
\mathbf 1_{a\geq1}+\mathbf 1_{b\geq1}.
\]

The derivative of its unique polynomial monomial is

\[
d(z_+^a z_-^b)
=a z_+^{a-1}z_-^b\,dz_+
 +b z_+^a z_-^{b-1}\,dz_-.
\]

Because `a+b>0`, this derivative has rank one. The quotient of one-forms
by derivatives consequently has dimension one exactly when both dotted
degrees are positive, and zero on the two axes.

There is at most one two-form of each bidegree. When it exists, `a,b>=1`,
and

\[
d\bigl(z_+^{a-1}z_-^b\,dz_+\bigr)
=-b z_+^{a-1}z_-^{b-1}\,dz_+\wedge dz_-.
\]

Its coefficient is nonzero over the rationals. Thus every two-form is
exact. Forms of higher exterior degree vanish because there are only two
variables. More generally, contraction with the Euler vector field
`z_plus*partial_plus+z_minus*partial_minus`, followed by the de Rham
derivative in either order and summed, multiplies a homogeneous form by
`a+b`. Division by this positive integer proves that all algebraic de
Rham cohomology at positive dotted weight vanishes.

Applying Theorem 2.9 gives the complete connected result:

| Native trace length | Connected cohomology at positive `(a,b)` |
|---|---|
| `2` | Dimension `1` if `a>=1` and `b>=1`; otherwise `0` |
| Every length greater than `2` | Dimension `0` |

No rank stabilization, finite charge interpolation, or finite-field
inference enters this calculation.

## Charge conjugation and all trace products

The original native adapter `su_trace_adapter_v1.py`, function
`conjugate_word`, reverses a trace of `Y` odd letters with sign
`(-1)^(Y+Y*(Y-1)/2)`. At length two this sign is minus one, and cyclically
reversing the two odd letters contributes a second minus one. Hence every
length-two trace, and in particular every connected cohomology generator,
has positive charge-conjugation parity.

The stable multitrace algebra is the free graded-commutative algebra on
the connected trace complex, and the classical differential preserves
each trace factor. Over the rationals, choose bases of connected
cohomology and of pairs in which the differential maps the first basis
element to the second. On a monomial containing such a pair, the reverse
substitution anticommutes with the differential to give multiplication by
the total number of occurrences of that pair. Dividing by this positive
integer contracts every monomial involving a contractible pair.
This proves that the full stable cohomology is freely generated by the
connected length-two classes, without discarding any trace length or
dotted weight.

Consequently the full stable pure-dotted cohomology has **positive charge
conjugation and even letter length only**. In particular its entire
negative-parity subspace vanishes, at every dotted bidegree and every
letter length. Specializing a stable boundary to a finite colour rank
remains a boundary.

## A complete finite-space vanishing criterion

Fix an arbitrary dotted weight, parity, and letter length `Y`. Suppose
the complete stable-to-finite trace evaluation is surjective at length
`Y`, and is injective at the **outgoing length `Y+1`**. Suppose also that
stable cohomology at length `Y` vanishes, as it does in negative parity.
Then finite-colour cohomology at length `Y` vanishes.

Indeed lift a finite closed cochain to the stable length-`Y` space.
Its stable derivative evaluates to zero. Injectivity at length `Y+1`
forces that derivative to vanish before imposing finite identities.
Stable exactness supplies an incoming primitive, whose finite evaluation
is an incoming primitive for the original finite cochain.

For the complete trace-coordinate quotient, surjectivity holds by its
definition. Equality of the **complete** stable and finite dimensions at
length `Y+1` therefore proves the required injectivity. Equality only at
length `Y` does not suffice. Neither a selected invariant ansatz nor a
sampled coefficient rank establishes this criterion.

## Descendants and proper products: precise remaining requirements

On a Cartan subalgebra of `SU(N)`, each positive dotted jet has `N-1`
independent odd coordinates. There are `2*(N-1)` odd coordinates of total
dotted degree one. An exterior monomial of length `Y` therefore has total
dotted degree at least

\[
Y+\max\{0,Y-2(N-1)\}.
\]

This is a uniform necessary bound; no target character is being counted.
If a proposed translation parent has smaller total degree, its **entire**
Cartan restriction is zero. Restriction commutes with ordinary dotted
translations. One must check the bound on every admissible parent; if it
does not exclude a parent, its full image still requires a certificate.
Pure-dotted targets have no parent under a translation that adds an odd
flavour coordinate, because all flavour degrees are nonnegative.

Every classical boundary restricts to zero on the Cartan: the classical
letter substitutions are graded commutators. A nonzero Cartan coefficient
therefore detects a nonzero classical class. This alone does not prove
primitivity. A proper negative-parity product contains a negative factor.
On diagonal fields charge conjugation acts by `(-1)^Y`; thus every
negative factor having nonzero restriction must have odd letter length.
To exclude all proper products, the trial must include every admissible
negative odd-length factor and prove that its **full closed subspace** has
zero Cartan image. The preceding stable/finite criterion can prove its
whole cohomology zero when its hypotheses hold. Otherwise an exact
factorization of its Cartan coefficient map through its complete outgoing
differential, or another complete argument, is required.

These facts give a joint detector only after all eligible factors and
translation parents have been covered. They neither assert existence of
a new finite-colour class nor replace the separate comparison with the
frozen primitive-family inventory or the complete perturbative decision.
