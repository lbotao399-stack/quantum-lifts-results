# Independent review of the terminal native derivative

Reviewed scope: the derivative of each supplied fourteen-first-jet trace
recipe, with every original native coordinate retained. This review does
not assert a complete704-dimensional invariant basis or any score gate.

## Algebra and implementation

The constructor explicitly opens every one of the fourteen occurrences,
including repeated instances of the same first jet. Cyclic movement of the
opened occurrence and movement of its scalar trace factor introduce no
physical sign because all coefficients are even. The original14-slot
Taylor permutation phase is recomputed for each opening. Every allowed
epsilon division and every native label is then retained. The final trace
pairing includes all52 native generators, giving all208 derivatives without
dividing by the degree.

The independent scalar reference uses one square-zero parameter only.
Its coefficient algebra is the ordinary dual-number algebra in this
calculation: there are no two distinct nonzero perturbation parameters to
generate a parity sign. Extracting its linear coefficient therefore gives
the ordinary coordinate derivative. No physical even field is changed
into a fermion.

The exact four weights are `(4,4,4,2)`. Besides the four separate Euler
identities, the highest-weight line has six off-diagonal stabilizers among
labels0,1,2 and three replacements of label3 by those labels. The code's
nine zero contractions agree with those repeated-label epsilon identities.
The52 gauge contractions are the complete native commutator variation;
trace cyclicity proves their vanishing before evaluation.

## Decisive checks performed

I independently read the opening, scalar differentiation, proof and
receipt verifier, and reran `verify.py`. It authenticates all832 literal
coordinate comparisons, all four original scalar-source comparisons,
the four Euler identities,52 flavour identities and208 gauge identities.

The stdlib checker does more than read recorded zero claims. It reconstructs
each native gauge tangent from the sparse52-generator matrices, extracts its
native coefficients from an independently selected invertible coordinate
minor, and checks all676 entries of the reconstructed commutator. There are
`52*4*676=140608` such entries per case and562432 across the four cases.
The gauge tangent rank is52; adjoining the twelve homogeneous flavour
relations gives rank64 at both primes. The resulting pointwise gradient
functional upper bound is exactly `208-64=144` on these assignments.

I additionally reran sixteen original literal scalar derivatives at
coordinates11,77,129,199 in each of the four cases. All sixteen agree with
the published complete derivative arrays; the explicit fresh values are
in `independent-scalar-controls.json`. This check imports the original
scalar oracle but not the new opened formula for its calculation.

The matched scientific checksum is
`7194e55d2c2d64d6bf66fb80607ed1ae36fc2ca89c31ceb574ee55475a78404e`.
The input/native-source dependencies and their shared role are explicit.

## Assessment and limits

Accepted as an exact full-native derivative oracle for each actual supplied
trace cochain, with a successful bounded control and deliberate recovery.
The native arithmetic bounds are valid at the registered primes. Neither
a finite-field zero nor the raw number208 of coordinates is used as an
injectivity proof.

In particular, on the audited generic assignments four points give at most
`4*144=576` independent derivative functionals. The complete terminal space
has dimension704, so four such points cannot suffice. Five or more points
still need an actual full minor and complete native invariant recipes,
potentially including literal Albert tensor networks. The904/9103/3720
adjacent-space and complete-action requirements remain open. No points are
awarded by this review.
