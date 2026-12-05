# Complete fortuitous quotients from the current and outgoing spaces

The native letters, Taylor coefficients, charge order, trace signs, finite
colour representation, and classical differential `Q0` are unchanged.
`V` denotes the complete stable cochain space at the requested native weight
and length `Y`; `W` denotes the complete stable space at the same weight and
length `Y+1`. `I` and `J` are their respective complete finite-colour identity
subspaces. `D` is the native map `Q0: V -> W`, and `pi_J` is specialization
to the finite outgoing space `W/J`. These letters label finite-dimensional
linear-algebra spaces; they introduce no new physical normalization.

All spaces and ranks in this proof are over the rationals.

## 1. Exact chain specialization

The symplectic first fundamental theorem expresses every invariant adjoint
tensor as a contraction of defining indices. Each adjoint is a symmetrized
pair of defining indices. Its contraction graph is a union of cycles, giving
defining-matrix traces and multitraces with the existing graded cyclic and
reversal signs. Consequently specialization from stable traces to the full
finite-rank cochains is surjective.

Repeated bosonic and fermionic species are projected with the full symmetric
and exterior projectors. The dotted and flavour raising groups are the even
reductive groups used by the native solver. In characteristic zero, applying
these projectors and taking a fixed highest-weight multiplicity space
preserves surjectivity. This argument concerns the even raising groups; it
does not assume semisimplicity of a general supergroup representation.

The native odd derivation preserves the five charges, increases length by
one, commutes with the even raising operators, and satisfies `Q0^2=0`.
It respects every finite-colour matrix identity. Hence `D(I)` is contained
in `J`, and specialization is a map of the complete complexes.

The current and outgoing identity dimensions are therefore the exact stable
character dimensions minus the exact finite-rank character dimensions.
The conservative stable comparison rank equal to the length includes all
possible defining-index Schur shapes of size twice that length. It gives the
same dimensions as one common sufficiently large rank for the whole complex.

## 2. Quotient identification without a predecessor rank

The stable source vectors whose finite specializations are closed form

```text
ker(pi_J D) = {v in V : Dv belongs to J}.
```

Finite source cycles are this space modulo `I`. Every finite boundary is
the specialization of a stable boundary, because specialization at the
preceding length is surjective. Such a stable boundary belongs to `ker D`
by nilpotence. On further quotienting finite cohomology by the image of
stable cohomology, the finite-boundary subspace is therefore already
included in the image of `ker D`. This gives the exact vector-space identity

```text
H^Y(C_finite) / image[H^Y(C_stable)]
    = ker(pi_J D) / (I + ker D).
```

The equality does not assume that stable cohomology vanishes. In particular,
it does not replace `ker D` by the image of the predecessor differential.

Map the class of `v` to the class of `Dv`. This maps onto
`(D(V) intersect J) / D(I)`: every element of the numerator is the derivative
of a stable source vector whose finite specialization is closed.

Changing `v` by an element of `I` changes `Dv` by an element of `D(I)`.
Changing `v` by a stable cycle changes `Dv` by zero. Conversely, if
`Dv = Di` for an identity `i`, then `v-i` belongs to `ker D`. Thus the map
is injective as well as surjective, proving

```text
H^Y(C_finite) / image[H^Y(C_stable)]
    = (D(V) intersect J) / D(I).
```

This is the complete classical fortuitous quotient. Ordinary finite
cohomology and its primitive-product quotient are different outputs.

## 3. Exact dimension formula

Rank-nullity and the dimension formula for a sum of two subspaces give

```text
dim ker(pi_J D) = dim V - rank(pi_J D),

dim(I + ker D)
  = dim I + dim ker D - dim(I intersect ker D)
  = dim I + dim V - rank D - dim(I intersect ker D).
```

Subtracting explicitly gives

```text
dim ker(pi_J D) - dim(I + ker D)
  = dim V - rank(pi_J D)
    - dim I - dim V + rank D + dim(I intersect ker D)
  = rank D - rank(pi_J D)
    - [dim I - dim(I intersect ker D)]
  = rank D - rank(pi_J D) - rank(D restricted to I).
```

No predecessor dimension, predecessor rank, or stable acyclicity condition
appears. Their abstract completeness and nilpotence enter only in the chain
specialization argument above.

## 4. Finite-frame and rank certificates

The constructor retains every current and outgoing stable cochain. A full
formal trace basis is checked against the independent stable character
dimension. Stable trace coordinates have no additional finite-rank
identities once all defining-index Schur shapes occur; the usual graded
cyclic and reversal identities remain imposed throughout.

At each finite rank, native matrix evaluation supplies a nonzero minor of
order equal to the independently computed finite character dimension.
That equality proves the evaluation frame is injective on the full finite
space. Thus evaluating `D(V)` in the outgoing frame computes precisely
`rank(pi_J D)`, without dropping any outgoing direction.

The complete source identities are reconstructed with rational coefficients.
Their designated free coordinates form an identity matrix, proving their
independence. Their number is `dim V - dim(V/I)`. Exact native vanishing,
certified either directly or by the bounded integer/CRT test, then proves
that they exhaust `I`.

A modular nonzero minor is only a rational rank lower bound. The stable
image rank `rank D` must have an independent rational upper proof, such as
complete exact integral elimination with a literally zero residual. The
same distinction applies to the identity image. No modular zero is promoted
to a characteristic-zero identity.

The following alternative saturation test is also exact. Suppose `rank D`
is known over the rationals, and nonzero minors give lower bounds for the
two subtracted ranks. The displayed dimension formula then gives an upper
bound on fortuity. If that many rationally closed representatives have
independent separating functionals as described next, the upper and lower
bounds agree. Both subtracted ranks are then saturated as well.

## 5. Representatives and separating functionals

A constructed representative is given as rational coefficients in the
complete current stable basis. Its entire literal native derivative is
reconstructed. Vanishing in the complete outgoing finite frame, together
with exact bounded identities, proves finite closure.

A separating functional acts on the complete stable outgoing word space.
It annihilates `D(I)` and is paired with every representative derivative.
An identity pairing matrix proves the representatives are independent in
`(D(V) intersect J)/D(I)`.

This is simultaneously a proof of finite nonexactness and of failure to
admit a stable closed lift. Indeed, a finite boundary lifts to `Q0 u+i`;
its derivative is `Q0 i`, which every such functional annihilates. A stable
closed lift also has derivative zero modulo `D(I)`.

Every column in these identity-image and detector pairings is retained.
Selecting one convenient homogeneous correction or omitting an identity
direction would invalidate the conclusion.

## 6. Implemented single-flavour domain

The registered implementation takes arbitrary native dotted weight `(a,b)`
with `a>=b>=0`, flavour highest weight `(m,0,0)`, admissible length `Y`, and
`Sp(N)` with `N>=3`. In this domain an allowed theta subset is either empty
or `{0}`. Each bosonic letter contributes one unit to `theta_1`; each odd
letter contributes zero. Therefore the source has exactly

```text
number of bosonic letters = m,
number of odd letters = Y-m.
```

The outgoing space has exactly `Y+1-m` odd letters. There are no omitted
fermion-degree blocks in this domain. All allowed derivative distributions
remain present, and all dotted raising equations are imposed with the
original divided-Taylor coefficients.

Mixed-flavour weights can have several coupled fermion-degree components.
The abstract quotient theorem remains true there, but the registered
implementation rejects those inputs until that full coupling is supported.
It does not apply a single-degree surrogate. Empty source or outgoing spaces
are exact boundary cases and must be retained as such; the constant unit,
when its grading is admitted, has an evident stable lift and zero fortuity.

The registered tasks are known-control validations. This theorem and its
implementation do not assert new-family novelty, primitive-product
independence, quantum lifting, or a Pro-budget discovery award.
