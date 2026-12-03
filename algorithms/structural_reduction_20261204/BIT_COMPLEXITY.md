# Uniform exact work bound for the registered family

This document concerns construction and **complete certificate verification**
for the output format in `REGISTER.json`: a native Pfaffian/primitive
operator DAG, complete quotient coordinates and correction coefficients,
both complete adjoints, full finite-relation descent, and its exact third
coordinate. The DAG is executable by `oracle.py`. Neither the old complete
solver nor this solver is required to print every coefficient of the fully
expanded source and correction polynomials. The cost of a later arbitrary
coefficient query, or full expansion of that DAG, is not asserted to be
polynomial. That is an output-format limitation shared with the fixed
complete reference, not an omitted acceptance check.

All inequalities below are deliberately conservative. They are bounds on
the implemented loops, independent of observed timings and answers.

## 1. Bounded native cores

Remove all canonical `S` factors from a native word. At the full first-action
quotient the remaining factors each consume at least one of six scalar
letters; each such factor contains at most one ghost of each kind. There
are at most six factors and at most18 letters in this core. Every ordered
orientation of the complete quotient satisfies the same bound.

The first adjoint is supported on one odd trace of length3 or5, with all
other traces `S`. Its complete second-predecessor construction replaces
one or two factors and introduces three scalar letters. Its nontrivial
core has at most10 first jets. This follows directly from the two calls
to `predecessors`: selecting two pure factors gives a five-letter core;
selecting that core with one pure factor gives at most eight letters;
selecting two other pure factors leaves two cores of length at most five.

The commuting-functional correction to the second adjoint has the full
ordered-quotient support, so the same18-letter bound applies. An inverse
one-loop reconnection can bring in at most two previously pure `S` factors.
If its two marked output letters are adjacent, the extra edge in the
complete inverse generator can belong to one more factor; in that case
both marked letters already belonged to a single factor. In either case
there are at most two newly nontrivial pure factors. The inverse
reconnection preserves the number of letters. Inverting its unique
second-jet merge adds one letter. Consequently **every queried source
coefficient has a core of at most23 letters**.

This is a uniform incidence argument. It does not pad a p6 parent list.
The implementation generates the complete incident set at each actual p,
including extra spectator reconnections that first become available at
larger p.

There are five first jets and twelve second jets. Every canonical core
with at most23 letters is included among sequences over17 letters with
an optional trace separator after each position. Their count is at most

```
sum_{length=0}^{23} 34^length < 34^24 < 2^123.
```

The surrounding number of identical `S` factors is fixed by the native
charges once the core is fixed. This count therefore bounds the number
of different incident words uniformly in p. It also bounds all source
queries, homotopy-transpose words and support inventories, even though
the actual sets may grow before all possible cores are available.

## 2. Complete finite relations and quotient matrices

`SFT_STRAIGHTENING.md` proves a complete56-row presentation for every p.
It also proves the entire grade0 and grade1 finite kernels vanish. The
grade2 quotient has six scalar slots. Its generator catalogue has at most
`4*3^3=108` types at the central weight; the three adjacent raising weights
obey the same bound. Non-pure types consume at least one scalar, so their
occupation recursion has at most six nontrivial factors. The pure
occupation is determined by the two remaining ghost counts.

The Cartan candidate partitions at most six factors. The independent
checker assigns at most six factors to at most six scalar-bearing planes.
Both retain all final multiplicity factorials and every matrix entry.
Their dimension is bounded independently of p. The actual controls at
p6,p7,p8 have257 coordinates; the upper-bound proof does not extrapolate
that observed number.

Every rational elimination has dimension bounded by the preceding finite
catalogue. The scalar source raising problem has exactly1000 monomials,
also independent of p. Thus no matrix dimension grows with p.

## 3. Pfaffian coefficient arithmetic

The candidate uses a four-component state: at most eight exterior bits,
at most two distinguished finite-path bits, nine scalar exponents at most
three, and the exponent of the original commuting double-path marker.
The last exponent ranges from0 to `p-6`; all other state spaces are fixed.
The independent original-log checker additionally retains two auxiliary
matrix indices and a trace tile count. All its nontrivial raw traces have
at most23 letters; pure spectator traces have length2. A bound for its
full intermediate state count is `2^35*(p+1)`.

The independent checker multiplies every `S` spectator literally. It does
not use the candidate's binomial identity. A naive state-pair multiplication
therefore takes at most `2^70*(p+1)^2` rational operations, and at most a
constant plus p such multiplications are needed for a coefficient. This
gives a polynomial bound even for the independent decisive check.

The candidate binomial formula is exact: the pure-trace polynomial is its
commuting bulk term plus a finite nilpotent term. The nilpotent order is
bounded by the six single ghost markers and the two finite path markers.
Only a fixed number of binomial summands survives. The added double paths
retain their original single commuting marker; replacing q separately
marked identical paths would instead introduce `q!`, which is expressly
not done here.

The C++ backend preserves the original trace-log tile count and its
`(-1)^(count+1)/(2*count)` coefficient. It checks every signed64-bit sum
and product with a signed128-bit intermediate and reports overflow as a
fatal error. Longer unsupported traces use the original Python integer
recurrence. No modular or floating arithmetic enters a certificate.

For the queried family, the finite catalogues give at most six absolute
unit transitions at one raw position and at most two starting matrix
states. Hence each raw integer state is bounded by

```
2 * 6^23 = 1,579,460,446,107,205,632 < 2^63.
```

The marker exponent stored per raw trace is at most11 because a bulk tile
has length2. Its packed5-bit field is sufficient for every queried trace,
for arbitrarily large p. The unrestricted bulk exponent in products is
a Python integer. The source's scalar exponents are at most3, so adding
two accepted scalar states cannot carry across a base8 digit. The relation
projector has smaller exponents. This statement does not apply to a
different scalar order or a new catalogue without its own bounds.

## 4. Coefficient heights

All local Pfaffian and homotopy coefficients on a bounded core are fixed
rational numbers. Native one-loop incidences have coefficients affine in
`N=p+5`, and the number of repeated spectator choices is polynomial in p.
The unbounded coefficient factors are powers of fixed integers, exact
binomial/falling-factorial factors, and factorials of integers at most
`p+23`. Their numerator and denominator bit lengths are bounded by a fixed
constant times `(p+23)*log2(p+24)`.

Literal spectator multiplication adds a fixed bounded local polynomial
each time; it is not repeated squaring of an arbitrary previously grown
coefficient. Thus this height bound follows from the product formula,
not from assuming that polynomially many rational operations automatically
have small numerators.

Each complete rational solve has a dimension bounded independently of p.
Clearing denominators and the determinant expansion multiply the preceding
height bound by another fixed constant. The whole-chain projector has at
most a constant plus `4*(p+1)` Casimir factors, whose nonzero eigenvalues
are bounded by a fixed quadratic polynomial in p. Its exact denominators
have polynomial bit length as well. Reconstructing its complete spectrum,
and checking every eigenvalue of its finite product, are included.

For a single explicit common envelope, every stored or computed rational
number in construction and verification has numerator and denominator
bit length at most

```
2^1024 * (p+1)^4.
```

This loose constant covers the at most23-letter core inventory, all
fixed-size determinant bounds, and the1000-monomial scalar calculation.
It is independent of rank, task outcome, machine and observed timing.

## 5. Complete operation and bit-work bounds

The inherited native code may still loop over repeated labelled spectator
positions. It is not charged as constant time. Its inverse Q1 enumeration
chooses two marked positions, at most a further edge, and traverses and
canonicalizes a word of length at most `2*p+3`. Its classical maps,
homotopy transposes and forward Q1 checks use a fixed number of such local
operations. With the bounded core inventory and the literal-product bound
above, `2^1024*(p+1)^12` is a common upper bound on rational operations,
index/word operations and emitted scalar entries for the **entire**
construction plus independent verifier. It includes:

- both generated adjoints and every entering Q0/Q1 column;
- all56 relation rows, their complete quotient coordinates and raw scores;
- every homogeneous presentation-kernel direction;
- full raising kernels and full source-action reconstruction;
- direct native Q1 on every incident parent in the independent checker;
- every independent original-log source coefficient and literal spectator;
- all correction equalities, projector eigenvalues and terminal generators;
- source/input hashes, complete receipt serialization and the executable DAG.

Using schoolbook integer multiplication and the Euclidean algorithm,
`16*(bits+1)^3` bounds each rational arithmetic operation including sign,
normalization and division. String conversion, hash input production and
word copying fit the same conservative envelope. Combining the two
explicit bounds gives the following simpler total bit-work bound:

```
new complete construction and verification <= 2^8192 * (p+1)^24.
```

Compilation of the fixed backend and authentication of the fixed public
source files add a constant. They are included in this bound and in actual
execution receipts. No remote cluster, external mathematical answer or
hidden cache is excluded from the measurement.

## 6. Comparison with the fixed complete reference

`REFERENCE_AUDIT.md` identifies the complete pinned references. Their
native distinct-plane conversion contains the row in
`CARTAN_SPECTATORS.md`, requiring at least `2^p` actual iterations. Even
granting free arithmetic to each iteration, and granting the reference its
already known universal terminal theorem, its complete bit work is at
least `2^p`. Exact arithmetic, source generation, certificate output and
verification only add work; none is subtracted from the reference bound.

Therefore the proved ratio is bounded by

```
2^8192 * (p+1)^24 / 2^p,
```

which tends to zero as the **same registered parameter p** tends to
infinity. The additional independent lower bound
`4^floor(sqrt(p-2))` from the reference's complete relation-character loop
would also suffice. No timing extrapolation or pair of upper bounds is
used.

The uniform result is an algorithmic correctness and cost statement. It
does not infer all-p nonvanishing from three examples. A zero coordinate,
failed continuation or failed exact check must retain its unsuccessful
label. The panel and both prospectively named harder tasks must each
finish successfully before this attempt can meet F-B08.
