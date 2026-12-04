# Complete following-basis coordinates and native trace-word duals

The registered formal following space has dimension 5699. Using its full
native basis as coordinates preserves the entire space. Every conversion
used below is checked as an equality of rational trace polynomials.

The complete 4687-dimensional formal outgoing image is expressed in this
basis by `formal_outgoing_coordinates.json.gz`. The independent source
identities give 188 classical images; their full coordinate vectors are
stored in `identity_outgoing_coordinates.json.gz`. No coordinate or identity
is omitted from either calculation.

The finite native evaluation matrix has 4687 rows and 5516 columns. An
isolated exact modular calculation finds rank 4565 and constructs all
122 kernel rows. Every kernel row is multiplied by the entire finite
matrix, and every one of the resulting 5516 coordinates vanishes. These
122 rows have distinct unit free coordinates, so they span its full
modular kernel.

Each kernel row is then applied to the exact formal outgoing coordinates.
The resulting formal residual vectors and all 188 source-identity images
are eliminated together in the complete 5699-dimensional coordinate space.
There is one independent remaining direction. Rational reconstruction
produces a representative with 1191 nonzero source-basis coefficients and
6171 canonical native trace monomials. Its entire classical residual
vanishes on the certified injective finite frame by the four-prime
bounded-CRT proof in `representative_proof.json`.

## Rational rank and dual extraction

The rank over the rationals of all 188 source-identity images is 121. This
is computed on their full 5699-dimensional exact coordinate matrix. Since
the following basis is independent and every coordinate equality has been
checked literally, this is also the rational rank of their native trace
polynomials.

The coordinate matrix of those 188 images together with the representative
residual has rank 122. An exact rational solve constructs a functional
which vanishes on every source-identity image and evaluates to one on that
residual.

The published functional acts on native trace monomials. To obtain it,
the constructor groups following-basis rows by their complete trace shape.
Within each shape, independent native trace-word coordinates determine
the basis coefficients. The largest square solve has size five. Solving
the transpose coordinate problem converts the rational functional into
55 explicit native trace-word coefficients. The constructor then evaluates
this final functional directly on every full native source-identity image
and on the full native representative residual. All 188 former pairings
are exactly zero and the latter pairing is exactly one.

Thus the final non-exactness certificate can be checked entirely with the
literal native differential and the printed trace-word functional. Its
verification does not require the intermediate coordinate solver.

The complete rank equalities are

```text
formal incoming rank + formal outgoing rank = 6940 + 4687 = 11627
closed finite source identities = 188 - 121 = 67
finite incoming rank = 6940 - 67 = 6873
finite cohomology dimension = 11439 - 6873 - 4565 = 1.
```

Formal acyclicity makes the complete universal closed-class image vanish.
The one-dimensional finite cohomology is therefore the full classical
fortuitous quotient in the registered omega sector. Primitive-family and
quantum-lifting questions require their separate certificates.

## Retained execution history

The initial quotient attempt was terminated by SIGKILL after constructing
the complete finite outgoing matrix. It had loaded large decoded
polynomial packets before making Python object copies of the dense matrix.
That failed attempt produced no candidate. Its source, input pins and log
are retained in the supplemental provenance archive.

The successful implementation streams and interns immutable native words,
performs complete finite matrix elimination in a separate process, and uses
the full following basis for subsequent coordinate arithmetic. This changes
storage and process boundaries while retaining every cochain, identity,
incoming image and correction direction. No performance or resource-budget
milestone is claimed.
