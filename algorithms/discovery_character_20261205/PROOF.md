# Complete character screening before fortuitous discovery

The symbols are the existing native ones: `Sp(N)=USp(2N)`,
`weight=(n_plus,n_minus,theta_1,theta_2,theta_3)`, letter count `Y`, classical
differential `Q0`, stable trace complex `C_stable`, finite-colour complex
`C_Sp(N)`, and finite-rank identity space `I_N`. No trace, divided-Taylor
letter, supercharge coefficient or grading is rescaled. Highest weights
refer to the even dotted `SL2` and flavour `SL3` actions used by the native
solver; the statement does not assume complete reducibility of a general
supergroup representation.

## 1. Every native letter and derivative distribution is included

A letter is `(a,b,theta)` with `a,b>=0`, with `theta` a subset of
`{0,1,2}`, and with `a+b+len(theta)>0`. Its five charge components are
`(a,b,1_(0 in theta),1_(1 in theta),1_(2 in theta))`, and its parity is
`(1+len(theta)) mod 2`. These are precisely the existing native conventions.
In particular, the excluded constant ghost is not reintroduced.

For fixed total weight and `Y` letters, each letter has total degree at
least one. The other `Y-1` letters therefore contribute at least `Y-1`.
Consequently every individual letter has total degree at most

```text
sum(weight) - Y + 1.
```

The constructor enumerates every letter obeying this forced bound and then
every nonnegative species multiplicity solving all five charge equations
and the length equation. There is no imposed derivative truncation. Its
histogram remembers separately the complete lists of bosonic and fermionic
species multiplicities, because that is all the colour character needs.
It does not replace different cochains by the same operator.

Permuting the two even Taylor coordinates, or the three odd coordinates,
induces an invertible graded linear map on this alphabet. The signs from
reordering the odd subset change basis vectors by signs; they do not change
weight multiplicities, colour-invariant dimensions or fermion degree.
The dimension cache may therefore sort the two even and three odd charge
entries. This step is restricted to computing characters. No operator,
differential coefficient, finite identity or representative is identified
under this permutation in a subsequent discovery calculation.

## 2. Exact finite-rank dimensions

For each bosonic species with multiplicity `m`, the colour factors are
`Sym^m(adjoint)`; for an odd species they are `Lambda^m(adjoint)`. The
complete signed cycle index of the corresponding symmetric-group
projector is used. A cycle type with `m_k` cycles of length `k` has
denominator `product(k^m_k m_k!)`, with the additional exterior sign
`(-1)^(m-number_of_cycles)` for an odd species.

For `Sp(N)`, the adjoint is `Sym^2(V)` in the original defining
representation. A cycle of length `k` consequently has power-sum character

```text
(p_k^2 + p_(2k))/2.
```

Expand the product over every cycle and sum the symmetric-group characters
over every Schur shape having equal adjacent row lengths and at most `2N`
rows. Equivalently, each allowed shape is

```text
(lambda_1,lambda_1,lambda_2,lambda_2,...), len(lambda)<=N.
```

These, and only these, have a symplectic invariant, of multiplicity one.
This computes the trace of the species permutation on the complete
invariant tensor space. Applying all the species cycle indices gives the
exact gauge-invariant multiplicity. All divisions are checked to be exact.
The constructor uses the public beta-number version of
Murnaghan--Nakayama. The independent checker instead enumerates actual
connected rim strips with no `2x2` square and the literal row-height sign.

For dotted highest weight `(a,b)`, subtract the weight multiplicity at
`(a+1,b-1)`. For flavour highest weight `(theta_1,theta_2,theta_3)`, apply
the complete six-term Weyl alternating sum with shifts

```text
(theta_1+sigma(0), theta_2+sigma(1)-1, theta_3+sigma(2)-2),
sigma a permutation of (0,1,2).
```

Terms having a negative entry are zero. These are the same raising-group
Weyl differences as the complete native solver. The colour projector and
these even-group projectors commute. The result is the full highest-weight
cochain dimension, resolved by fermion degree, with every finite-colour
identity already accounted for by the finite-rank character.

## 3. Stabilization and surjective specialization

Every adjoint has two defining indices, symmetrized. The tensor product
of `Y` adjoints is a direct summand of `V^tensor(2Y)`. Thus every possible
Schur shape has at most `2Y` rows. At comparison rank `N=Y`, no admissible
symplectic invariant shape can disappear from a dimension restriction.
The empty tensor uses comparison rank one. The computation deliberately
uses this conservative, proved stability bound for every length.

The stronger stable bound already proved in `sp3_method.md` also follows
by adding `Y` horizontal two-box strips, but it is unnecessary here.
Different reported comparison ranks at different lengths produce the
same dimensions as one fixed comparison rank larger than the maximum
length of the whole complex. They do not define incompatible
length-dependent differentials.

The symplectic first fundamental theorem expresses every adjoint invariant
as contractions of the defining indices. A symmetrized index pair is a
degree-two vertex of the contraction graph. Every connected component is
therefore a cycle, and the corresponding contraction is a defining-matrix
trace. Cyclicity, reversal and permutation of odd letters give exactly the
native trace signs. Consequently the full finite space is trace-generated;
stable-to-finite specialization is surjective. Symmetrization of repeated
even letters, antisymmetrization of odd letters, and taking even-group
highest weights preserve this surjectivity in characteristic zero.

In particular, at every length,

```text
dim(I_N) = dim(C_stable) - dim(C_Sp(N)).
```

These dimensions require no selected evaluation points or presumed random
rank. They follow from complete invariant characters and surjectivity.
The code verifies nonnegativity separately in every fermion degree.

The inherited proof and conventions are in
[`../native_solver_20261204/sp3_method.md`](../native_solver_20261204/sp3_method.md),
sections “Complete formal generation” and “Stabilization of the complete
adjacent complex”. The present screen applies those arguments uniformly
to every native weight and length; it never assumes that stable
cohomology is zero.

## 4. The exact fortuity bound

`Q0` preserves the five weights, increases `Y` by one, commutes with the
even raising operations and descends under trace specialization. Since a
polynomial identity remains zero after the native derivation, `I_N` is a
subcomplex. At the fixed highest weight there is a short exact sequence

```text
0 -> I_N -> C_stable -> C_Sp(N) -> 0.
```

Take an arbitrary closed finite cochain and lift it to a stable cochain
`c`. Its derivative `Q0 c` specializes to zero, hence belongs to `I_N` at
length `Y+1`. It is closed because `Q0^2 c=0`.

Choose a different stable lift `c+i`, with `i` an identity at length `Y`.
The derivative changes by `Q0 i`, a boundary of the identity complex.
Change the finite representative by a finite boundary and lift its
preimage to `u`. The new stable representative can be written
`c+Q0 u+i`; its derivative again differs by `Q0 i`, because `Q0^2 u=0`.
Thus the cohomology class of `Q0 c` in the identity complex is well-defined.

Its vanishing means exactly that `Q0 c=Q0 i` for some identity `i` at
length `Y`. Then `c-i` is a stable closed lift of the original finite
class. Conversely a stable closed lift has zero connecting class.
Therefore the connecting map has kernel precisely the image of stable
cohomology, and induces an injection

```text
H^Y(C_Sp(N)) / image[H^Y(C_stable)]  ->  H^(Y+1)(I_N).
```

The left side is the complete classical fortuitous quotient; it is not the
ordinary finite cohomology. Consequently

```text
0 <= dim(fortuitous quotient at Y)
   <= min(dim(C_Sp(N) at Y), dim(I_N at Y+1)).
```

If the outgoing identity dimension is zero, the fortuitous quotient is
exactly zero. This holds even if the middle or incoming identity spaces
are nonzero. Ordinary cohomology may remain nonzero, but every class in it
has a stable closed lift. If the upper bound is positive the result is
only an unresolved interval; neither a cocycle nor a primitive generator
is asserted. A zero alternating sum of dimensions is never used as a
cohomology vanishing argument.

## 5. Algorithmic use and limits

An unseeded discovery driver can run this screen before allocating any
trace-word basis, native differential, finite evaluation frame, relation
matrix, kernel, dual or representative. It can omit exactly the sectors
whose fortuitous quotient is proved zero and send all remaining sectors
to the complete native solver. The test is lossless for classical
fortuitous discovery in the specified highest-weight domain.

It does not discard any unresolved sector, infer primitive independence,
decide a quantum lift, or certify a complete charge-level frontier. Its
timing is a standalone screening-stage measurement. It is not a claimed
tenfold end-to-end speedup or a Pro-budget discovery trial.
