# Independent decisive check of the direct physical probe

## Verdict

The complete new **leading free-radial Konishi correlator** is accepted in
its declared scope. It contains every23-by23 multiplicity entry and every
69-by69 flavour entry, uses the original primitive physical representatives,
and keeps every native derivative allowed in the input block. No state or
observable is constructed with a projection.

The unchanged L-G01 gate remains open. The input states are harmonic for
the first interacting physical supercharge and its free radial adjoint.
The completed interacting survivor space has not been identified. Neither
this exact correlator nor the algebraic properties of its characteristic
polynomial establish a chaos result. The score increment is zero.

## Independent reconstruction

[verify_probe.py](verify_probe.py) imports neither the construction script,
FLINT, SymPy, nor the historical native runtime. It uses Python's
standard-library `Fraction` arithmetic, sparse summation, independent signed
trace canonicalization, rational elimination, and explicit finite-field
polynomial arithmetic. The complete receipt is
[independent-probe.json](independent-probe.json).

The shared mathematical inputs are the previously published complete finite
physical Wick Gram matrices, native trace bases, and simultaneous harmonic
solutions in `physical_block_20261124`. Their hashes are checked against
the construction packet and the original source manifest. This review
reconstructs the complete **new insertion** from those inputs. It does not
claim a fresh independent computation of the original gauge-colour Wick
matrices.

| Exact independent check | Complete coverage |
|---|---:|
| Native formal basis rows | 1539 |
| Full native monomial occurrences | 51368 |
| Finite native directions | 1168 |
| Finite-colour relations | 371 |
| Primitive physical representatives | 23 |
| Explicit flavour-weight polynomials | 69 |
| Multiplicity metric entries | 529 |
| Multiplicity probe entries | 529 |
| Full flavour metric entries | 4761 |
| Full flavour probe entries | 4761 |

For every formal polynomial, the verifier reconstructs the exact scalar
mode weight from every literal native monomial. A scalar Taylor letter
with jet degrees `(a,b)` contributes `1/(a+b+1)`. The entire polynomial
has one weight; that statement is checked rather than presumed. Every
nonzero physical Gram pairing has equal weights on its two sides.

The verifier rebuilds every primitive trace polynomial from the complete
raw harmonic solution, derives its signed greatest common divisor, and
checks the exact normalized finite-basis coordinates. It then verifies
both complete supercharge/radial-adjoint equations on each state. This
prevents a hidden change from raw integer-kernel normalization to primitive
operator normalization.

All finite-colour null relations are checked in the injective finite
coordinate frame. Weight compatibility is checked on every nonzero
embedding coefficient, so the insertion preserves every finite relation.
No selected relation is discarded.

The complete69-state flavour representation is reconstructed by a separately
written graded cyclic/reversal trace canonicalizer and explicit flavour
permutations. All69 polynomial identities are checked. The exact SU(3)
invariance of the scalar probe then fixes all three diagonal copies and
all cross-weight zeros. Cross-length zeros follow from the actual free
bilinear contraction and the literal field counts. They are not asserted
at finite coupling.

## Normalization, covariance and exact spectrum

The canonical native scalar has radial primary norm1. Direct cylinder
mode expansion gives the scalar weight `1/(a+b+1)`. The unit local
two-point normalization of the Konishi probe contributes

\[
\frac1{\sqrt{3\dim\operatorname{USp}(4)}}=\frac1{\sqrt{30}}.
\]

The saved rational form is therefore **sqrt(30) times** the normalized
physical probe. Its generalized eigenvalue variable is correspondingly
sqrt(30) times the physical eigenvalue.

The verifier reconstructs both forms under the published invertible basis
change, including mixtures of different lengths and of stable and
fortuitous directions. It checks the complete generalized-action similarity
identity. The result is independent of a coordinate choice on the declared
23-dimensional state space.

The characteristic polynomial is recomputed from all exact power traces
and Newton identities. This agrees with the construction's matrix
characteristic polynomial. All six exported invariant moments and the
complete factorization are also independently checked.

The length-six degree21 factor is irreducible over the rationals. The
verifier independently finds prime163, checks that the degree is preserved,
and performs the complete irreducibility test on its monic reduction:

\[
x^{163^{21}}-x=0\pmod{f},
\qquad
\gcd(f,x^{163^7}-x)=\gcd(f,x^{163^3}-x)=1.
\]

The two prime divisors of21 are3 and7, so these conditions are exhaustive.
The independent monic reduction is matched exactly to the construction's
published integer-polynomial reduction. Reduction irreducibility proves
rational irreducibility; characteristic zero gives separability.

Complete rational LDL decompositions independently prove positive
definiteness of the physical metric and the strict generalized spectral
bounds

\[
\begin{array}{c|c|c}
\text{native length}&\text{multiplicity}&
\sqrt{30}\,\text{physical eigenvalues}\\\hline
6&21&(0,4)\\
7&1&(4,6)\\
8&1&(6,7)
\end{array}
\]

Thus the23 multiplicity eigenvalues are distinct. Each occurs three times
in the entire flavour triplet. Arithmetic irreducibility and distinctness
do not establish Wigner-Dyson correlations or a physical chaos limit.

## Corruption controls

The independent verifier rejects all five deliberate changes:

1. Replacing every scalar derivative weight `1/(a+b+1)` by1, which changes
   the fully reconstructed physical matrix.
2. Omitting the whole fortuitous native-length-seven block.
3. Doubling the normalized probe.
4. Adding a forbidden cross-flavour entry.
5. Doubling a primitive physical state while retaining its declared
   representative.

These are checks of actual mathematical differences and complete-domain
requirements, not stored success flags. The final receipt records hashes
of the exact probe and both implementations; it rejects changes to those
files during verification.

## Physical scope and remaining gate

The physical free pairing and the first interacting supersymmetry
conditions are verified. The full interacting-survivor dimension is not.
An arbitrarily small nonzero coupling can remove a leading harmonic state
if a higher-order obstruction is present; that disappearance is not a
small perturbation of a23-dimensional spectrum.

The independent full conserved-charge-line calculation in
[INDEX.md](INDEX.md) gives exactly

\[
2-28+31-2=3.
\]

It therefore does not provide absolute-index-equals-23 saturation. This
does not prove any of the23 states lifts. A complete physical-survival and
mixing argument remains necessary before the result can be used as a
chaos diagnostic on genuine interacting BPS survivors.

## Reproduction

After restoring the published input artifacts and running the construction:

```sh
python algorithms/chaos_observable_20261208/verify_probe.py
python algorithms/chaos_observable_20261208/index.py
python algorithms/chaos_observable_20261208/index_independent.py
```

The independent commands need only Python's standard library. No target
spectrum statistics, omitted-state assumption, new coupling normalization,
or scoring-policy change is used.
