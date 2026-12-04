# Complete mixed-flavour relative-image construction

This extends the construction in
[`discovery_quotient_20261205/PROOF.md`](../discovery_quotient_20261205/PROOF.md).
It uses the same native letters, Taylor coefficients, signed trace
identifications and `Q0`. The group is `Sp(N)=USp(2N)`, with `N>=3`.
The input is the complete dominant native weight `(a,b,m1,m2,m3)` and
length. Every allowed derivative distribution and every allowed letter
type remains present. No highest-weight flavour component is deleted.

## Why the single-degree implementation did not extend directly

In the native convention a letter with an even number of theta indices
is fermionic, and a letter with an odd number is bosonic. At mixed
flavour weight a complete highest-weight cochain space can therefore
contain several fermion degrees at the same length and charges. A
literal `Q0` image can have terms at both one higher and one lower
fermion degree. Images from different source degrees can occupy the
same target degree and cancel there.

Consequently, adding answers obtained from separately solved source
degrees does not implement the complete quotient. The new constructor
flattens every source degree into **one source basis** and every target
degree into **one target basis**. It applies `Q0` to the full source,
computes its complete rational rank, computes every finite source
identity, and performs candidate and identity-image elimination on the
joint target coordinates. Degree splitting is used only to evaluate
polynomial coordinates efficiently.

## Complete source and target

`native.contents` enumerates all native letter multisets at the requested
charges and length. Native canonical multitraces impose cyclicity,
symplectic reversal and the fermion signs. `native.highest_weights`
solves every native raising equation exactly over the integers, grouped
by trace shape. Its rows are homogeneous in fermion degree.

For each degree, the number of generated independent rows must equal
the exact stable character multiplicity. The stable rank used for this
check is at least the length, which is within the stable range for all
tensor factors in the character calculation. Independence is checked by
a nonzero modular minor, which is also a rational independence proof.
Thus the generated rows span the complete stable highest-weight space.
The same construction and check are performed for the outgoing length.

## One finite frame containing all degrees

The existing skeleton consists of the jet order and theta count of every
letter. Raising operators preserve it. Independent rescaling of each
full jet-order/type alphabet separates its polynomial subspaces, so the
complete highest-weight space and its finite-colour quotient are direct
sums over these skeletons. The exact character is computed for every
skeleton, including multiplicity-zero skeletons.

`mixed_frame.character_frame` groups the entire stable basis by skeleton.
Each block uses its actual fermion degree and the unchanged native
integer matrix/exterior evaluator. All finite block dimensions are
included. For every positive-dimensional block an evaluation minor
saturates the independently calculated finite character dimension. The
minor is nonzero modulo `1000003`, hence nonzero over the rationals.
Combining these block minors gives an injective frame on the complete
finite quotient. A zero-dimensional block needs no coordinate; its
vanishing follows from its exact character dimension.

Each frame records both the block degree and its literal source rows.
Every row evaluation is projected into **all** recorded skeletons and
the evaluated coordinates are concatenated in a fixed order. An input
word at a skeleton absent from the complete frame causes an assertion;
it is never silently discarded. In particular, all different-degree
terms of a `Q0` image are retained in the same evaluated row.

## Characteristic-zero identity and closure proofs

The source frame has rank equal to the exact finite source dimension.
Taking every nonpivot source row gives a complete modular relation
space. Rational reconstruction is followed by a separate bounded
integer proof, not treated as a proof on its own. The reconstructed
relations have an identity matrix in their free source coordinates, so
they are independent. Their count equals the complete stable dimension
minus the complete finite dimension. Once the zero proofs pass, they
are the entire finite source identity kernel.

The proof clears denominators in each whole polynomial row before
projecting it into skeletons. Projection never increases the sum of
absolute integer coefficients. Every integer matrix entry in the native
frames has absolute value at most `2`. The inherited native bound for
length `length`, matrix rank `rank`, and degree `degree` is

```text
maximum cleared-row coefficient L1 sum
    * factorial(degree) * (4 * rank)**length.
```

For the mixed frame the constructor uses the largest block degree in
this bound. This bounds every coordinate in every block because each
block degree is no larger and each projected row has no larger
coefficient L1 sum. Every coordinate is independently computed modulo
distinct primes until their product is strictly larger than twice the
integer bound. All residues zero then proves every integer coordinate
is zero. Frame injectivity proves the original finite polynomial is
zero. This applies to every source identity and every generated closed
representative's full outgoing image.

The integer/exterior evaluator's degree and alphabet limits are checked
before a frame call. Reconstruction and bounded-zero verification have
finite prime budgets. Exhaustion or an unsupported input is an unknown
result, never a zero fortuitous dimension.

## The quotient and exact upper/lower equality

Use the same notation as the preceding relative-image proof: `V` and
`W` are the complete stable source and target, `I` and `J` their complete
finite identity kernels, and `D` is the literal outgoing `Q0`. The
finite fortuitous quotient is canonically

```text
(D(V) intersect J) / D(I).
```

Indeed, the preimage of finite closed vectors is the kernel of the
finite specialization of `D`. Quotienting it by `I` and the stable
closed vectors gives exactly the displayed quotient under `D`.
Finite boundaries are already in the specialized stable closed image,
since the preceding specialization is surjective and `Q0**2=0`.
No stable acyclicity assumption occurs.

The construction obtains the exact rational rank of `D` with the
arbitrary-precision sparse backend. A nonzero finite-image minor gives
a rational lower bound for the finite-image rank. All source identities
are reconstructed and their joint `D` images have an exact rational
rank. Hence

```text
rank_Q(D)
    - finite-image minor rank
    - rank_Q(D on the entire source identity kernel)
```

is an upper bound for fortuity. The constructor then generates that
many exact finite-closed representatives. Their connecting images have
rational detectors annihilating **every** source-identity image, with
the identity matrix of exact pairings on the generated representatives.
This is the matching lower bound. Equality certifies the whole quotient
and simultaneously proves that the chosen finite-image minor has the
full rational rank. Failure to match the two bounds aborts the result.

All ranks, relations, candidates and detectors in this argument are
computed jointly across the complete degree direct sum. A numerical
choice of one source degree or one homogeneous solution cannot satisfy
this certificate.

## Scope of an accepted packet

An accepted packet decides the complete classical fortuitous quotient
at exactly its group, highest weight and length. It does not by itself
decide the proper-product/descendant quotient, primitive novelty, any
quantum differential, or physical protection. Characters alone decide
the special cases of zero complete finite source or zero complete
outgoing identity space, by the same relative-image formula. Those
early exclusions retain complete source pins and timing receipts.

The old published single-flavour constructor and its certificates remain
unchanged. The new constructor reads definitions only; it receives no
archived basis, rank, identity, candidate, frame or detector as input.
