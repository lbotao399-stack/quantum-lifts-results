# Independent review: the stable symplectic complex and symbolic Cartan restriction

Date: 2026-12-05, Asia/Shanghai.

**Verdict:** the uniform reductions below are valid under the stated
stable single-trace completeness input. They concern the universal trace
complex before finite-rank identities. They prove neither finite-rank
Cartan injectivity nor existence or survival of a new fortuitous class.
No new task-dependent numerical calculation was used in this review.

`C`, `I`, `Q0`, and `Y` retain their existing repository meanings:
universal trace complex, finite-rank identity subcomplex, classical
differential, and number of letters. Every native jet and its original
Grassmann parity is retained. The review uses no new normalization.

## 1. Primary input and precise relative complex

Chang and Yin, *1/16 BPS States in N=4 SYM*, arXiv:1305.6314v2,
section 3 identifies the relative complex using the superfield with its
constant mode excluded. Section 4, equation (4.5), supplies complete
stable single-trace cohomology representatives: arbitrary allowed
external derivatives of graded-symmetrized products of first derivatives
of that superfield. Both even Taylor variables and all three odd
variables occur. This is a full relative jet statement, not a
derivative-free truncation. Equation (4.6) counts those classes.

The paper's separate finite-rank conjecture in section 5 is not used.
Finite-rank fortuitous classes remain possible and are precisely the
reason to retain the identity complex.

The component convention bridge is the unchanged relative native
differential: `Q0` replaces one native letter by its complete signed
quadratic expression, increases `Y` by one, and preserves all native
weights. Divided Taylor coefficients are an invertible basis change;
this argument does not rescale the differential.

Primary source: <https://arxiv.org/pdf/1305.6314>.

## 2. Graded colour reversal is a chain involution

The native symplectic trace relation reverses a trace, multiplies by
`(-1)^Y`, and includes the Grassmann sign for reversing its odd
coefficients. Concretely, the latter sign counts all pairs of odd
letters whose order is reversed. This is exactly the trace action of
the colour Lie algebra automorphism sending a matrix to minus its
transpose, with the symplectic conjugation cancelling inside a trace.

The minus transpose is an even Lie algebra automorphism. The
Chevalley--Eilenberg differential is functorial under it. Thus the full
`Q0` commutes with this reversal, including every component and jet.
Applying reversal twice restores each trace and every coefficient.

Colour reversal acts on no Taylor or flavour variable. It therefore
commutes with all external derivatives, including the odd derivatives
with their original graded Leibniz signs. For two homogeneous factors,
the sign from reversing their parities after an odd derivative is
exactly the sign obtained by differentiating the reversed product.
No quantum covariance of a classical odd transport is inferred.

Over the rationals, the two reversal eigenspaces split by the exact
projectors `(identity + reversal)/2` and `(identity - reversal)/2`.
Taking the invariant quotient on the single-trace complex commutes
with classical cohomology. The division by two is a proof projector;
it is not a trace normalization.

## 3. Odd-length stable symplectic cohomology is zero

Reversing a fully graded-symmetrized first-derivative trace contributes
the same Grassmann sign already present in its graded symmetrization.
The two Grassmann signs cancel. The remaining reversal eigenvalue of
that cohomology representative is exactly `(-1)^Y`.

External derivatives preserve the number of letters and commute with
reversal. Consequently, every representative in the complete stable
single-trace basis of equation (4.5) has that same eigenvalue. The
single-trace symplectic quotient retains only even `Y` cohomology.

Before finite-colour identities, multitraces form the free
supercommutative algebra on the single-trace complex. `Q0` acts as a
graded derivation and does not join two distinct traces. Over the
rationals, its cohomology is the free supercommutative algebra on
single-trace cohomology. This can be checked after splitting a complex
into cohomology representatives and contractible two-term pairs: the
free algebra on each contractible pair has only its constant
cohomology, with division by positive integers allowed. At every fixed
native weight only finitely many terms occur.

All surviving connected generators have even length. Every product
of them therefore has even total length. Hence

```text
H_Y(C) = 0 whenever Y is odd.
```

This is uniform in all native charges. Taking a specified even
highest-weight multiplicity preserves the conclusion. It replaces an
odd-length formal acyclicity calculation once the above convention and
completeness inputs are included in the frozen generic manifest.

The projection order is essential: first project the SINGLE-TRACE
complex, then form the free multitrace algebra. Taking invariants of
the whole unitary multitrace complex instead would incorrectly retain
products of two removed odd-length single traces. For example, the
product of two formal cubic scalar traces is globally reversal even,
while both cubic traces are individually zero in the symplectic
quotient.

This proof excludes the constant ghost mode. Absolute Lie algebra
cohomology, which contains that mode, is not within its scope.

## 4. Stable Cartan restriction is injective on cohomology

There is a stronger consequence useful for the identity algorithm.
Consider universal Cartan restriction, allowing arbitrarily many
diagonal symplectic colour pairs. It is different from Cartan
restriction at the finite rank whose identities define `I`.

### Single traces

Abelianizing a trace means grading-commuting its native component
letters. The resulting monomial has the exact sorting sign; a repeated
odd component gives zero. On the subspace of fully
graded-symmetrized traces, this map is injective: a nonzero symmetrized
word has its nonzero monomial coefficient, and distinct multisets of
component letters have distinct monomials. Factorials multiplying
repeated even components are nonzero in characteristic zero.

External differentiation preserves this symmetrized subspace: it
replaces one factor at a time and the full sum retains its graded
permutation invariance. Hence the complete stable representatives in
section 1 all lie in this subspace. Classical boundaries have zero
abelianization because native `Q0` is built from graded colour
commutators. A nonzero stable single-trace cohomology class therefore
has nonzero universal Cartan restriction.

For the symplectic quotient, odd-length traces vanish and each
even-length trace evaluates to twice the sum over diagonal colour
pairs. This is the original defining-representation trace. The factor
two is nonzero and does not change the injection statement; it is
retained whenever a trace is evaluated.

### Products of traces

Universal power sums of distinct graded component monomials have no
polynomial relations apart from their supercommutativity. To prove
this directly, take a finite proposed relation and choose its maximal
number of trace factors. Evaluate with at least that many independent
diagonal colour pairs, and extract a monomial supported on distinct
colours for all those factors. Terms with fewer factors cannot
contribute. Among the terms with maximal factor count, only
permutations of the same list of component monomials contribute.
Their coefficient is the original coefficient multiplied by nonzero
factorials and the retained power of two. Graded signs agree with the
native ordering. Repeated odd generators are already zero in the
free supercommutative algebra and are never basis monomials. Every
coefficient of the proposed relation must therefore vanish.

The free supercommutative algebra on an injected vector space remains
injected over the rationals. Combining this with section 3 and the
single-trace result proves that universal Cartan restriction is
injective on all stable symplectic cohomology.

This argument concerns arbitrarily large rank, or any sufficient rank
for the fixed finite expression. It does not cancel finite-rank
power-sum relations. It must not be cited as finite-rank Cartan
injectivity.

## 5. Exact replacement for the formal boundary intersection

On every complete identity vector in `I_(Y+1)`, apply its full literal
`Q0` and its exact symbolic universal Cartan restriction together.
Universal boundaries have zero image under both maps. Conversely,
any vector in their simultaneous kernel is a universal classical
cycle with zero universal Cartan class. Section 4 makes its universal
cohomology class zero. Therefore

```text
ker(Q0, universal Cartan) on I_(Y+1)
  = I_(Y+1) intersect Q0(C_Y).
```

The existing exact-sequence description of the fortuitous quotient
becomes

```text
ker(Q0, universal Cartan) on I_(Y+1) / Q0(I_Y).
```

No assumption that the terminal stable cohomology vanishes is made.
If `Y` is odd, section 3 also makes this the complete finite middle
cohomology, since its stable middle cohomology is zero.

This removes a need to construct the entire formal boundary matrix
merely to identify the intersection. It does not remove the need for
complete finite identity spaces, complete coupled differential
components, exact ranks, or an explicit rational preimage when a new
representative is required.

### Implementable exact Cartan normal form

For each native trace word, sort its component letters using the
original odd-letter permutation sign. Drop odd-length traces and
words with a repeated odd component. Retain the remaining even-length
trace monomial as its original literal trace, and combine identical
trace products with the usual native multitrace Koszul signs.

Those formal trace monomials are the independent universal power-sum
coordinates proved above. No finite numerical frame is involved, and
no scalar normalization is introduced. Exact equality of this whole
sparse polynomial is a Cartan equality. A few sampled Cartan values
can give a rank lower bound, but zeros at those values cannot be
substituted for this complete symbolic kernel.

The complete identity basis may first be obtained from modular unit
minors and exact character dimensions. A kernel or positive quotient
computed only modulo one prime still requires a rational upper bound
or exact reconstruction. In particular, a nonzero modular dimension
alone is not a characteristic-zero positive discovery certificate.

## 6. Scope of the independent character recurrence

An independent de Rham character check must keep the degree shift:
trace length `Y` corresponds to cyclic degree `Y-1`. At positive
weight, the relevant quotient of polynomial superforms in degree
`Y-1` has the same dimension as the closed forms in degree `Y`.
Euler contraction proves exactness of this positive-weight complex.
Thus the alternating tail of full superform dimensions beginning at
degree `Y` computes the single-trace cohomology dimension.

It is not the quotient of degree-`Y` forms by exact degree-`Y` forms.
For a single even Taylor variable, the `Y=1` trace of any positive
derivative is present before removing the odd-length symplectic
generators; the incorrectly unshifted quotient would erase it.

For a symplectic character, discard odd-length connected generators
before the exact bosonic/fermionic product expansion. A global even-
length projection of the unitary multitrace character is not the
symplectic character.

Numerical checks on prospectively fixed old controls can test the
implementation and convention bridge. They neither replace the
uniform proof nor provide target-dependent data for a later new
discovery trial.

## Relation to the other review

`REVIEW_QUANTUM_AND_TRIAL.md` correctly says that the quantum
Cartan-image theorem alone does not imply stable acyclicity. Sections
1--4 here supply a separate, explicit stable theorem and its primary
completeness input. This new uniform proof discharges that particular
generic obligation for odd `Y`; it leaves all finite-rank,
primitive-independence, quantum-target and trial-budget obligations
unchanged.
