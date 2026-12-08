# Independent review: augmented Sp(4) incoming criterion

Date: 2026-12-04, Asia/Shanghai.

**Verdict: the proposed sufficient criterion and the reviewed Cartan code
are correct.** This is a prospective proof/code review. It does not assert
that the required rank-196 minor has already been obtained. No identity
generation or rank search was performed for this review.

Reviewed source: `algorithms/sp4_incoming_20261204/augmented_identity_rank.py`,
SHA256 `35217e4a28e538bb121d59a454ad78969d4ed35d7569b245efda6ff1b70f3802`.
The packed arithmetic remains the source reviewed in
`2026-12-04-sp4-packed-rank-review.md` and `PACKED_RANK_PROOF.md`.

## 1. Exact sufficient criterion

Use the already established universal native complex `C`, its exact Sp(4)
identity subcomplex `I`, and the finite quotient `C/I`, at fixed charge
`(8,3,3;0,0)`. All dimensions refer to the complete highest-weight spaces.
Their exactness under this restriction follows from the characteristic-zero
semisimplicity used in the established character certificates. The existing
complete calculations give

```text
dim C11 = 9521,
rank(Q0 : C10 -> C11) = 3767,
rank(Q0 : C11 -> C12) = 5754,
9521 - 3767 - 5754 = 0,

dim I11 = 132,
dim I12 = 311,
dim (C11/I11) = 9389.
```

Suppose independently certified rational lower bounds establish

```text
rank(Q0 : I11 -> I12) >= 115,
rank(384 full-image functionals, 4 Cartan functionals on I12) >= 196.
```

Every vector in `Q0(I11)` is killed by all 388 functionals: the first 384
vanish by exact nilpotence, and the last four vanish because Cartan
restriction kills every universal classical boundary. Consequently

```text
Q0(I11) is contained in the combined kernel on I12,
115 <= dim Q0(I11)
    <= dim combined kernel
    <= 311 - 196
     = 115.
```

Every inequality is an equality. Thus the image rank is exactly 115, the
combined rank is exactly 196, and its full rational kernel is exactly
`Q0(I11)`. No injectivity of the feature compression or of the four Cartan
functionals is assumed.

If a cycle in `I12` becomes a boundary in `C12`, its complete `Q0` image
vanishes and each Cartan functional vanishes. It therefore lies in the
combined kernel and hence in `Q0(I11)`. This proves that

```text
H12(I) -> H12(C)
```

is injective. The exact cohomology sequence contains

```text
H11(C) -> H11(C/I) -> H12(I) -> H12(C).
```

The first term is zero and the last displayed map is injective, so
`H11(C/I)=0`. Neither `H12(I)=0` nor `H12(C)=0` is required. In particular,
Cartan-detected nonzero identity cohomology at length twelve is permitted.

An equivalent direct finite-rank calculation is

```text
dim ker(Q0|I11) = 132 - 115 = 17,
rank(Q0 : finite C10 -> finite C11) = 3767 - 17 = 3750,

Q0(C11) intersect I12 = Q0(I11),
rank(Q0 : finite C11 -> finite C12) = 5754 - 115 = 5639,

9389 - 3750 - 5639 = 0.
```

The intersection equality follows from the same combined-kernel argument.
These ranks differ from those conditional on the earlier, unachieved
116/195 criterion; that earlier conditional calculation must not be cited
as the ranks established by this augmented criterion.

## 2. Why the Cartan functionals kill all universal boundaries

The functionals evaluate the universal trace algebra on diagonal matrices
in the Cartan of Sp(6). They do not evaluate an Sp(4) observable: an Sp(4)
identity can remain nonzero at this larger rank. Faithfulness at rank six
is unnecessary for a lower-bound certificate.

At each fixed point, the three native scalar letters receive even
scalar entries, the three two-index native letters receive odd entries in
the exterior algebra on two generators, and the three-index native letter
receives an even entry in its top exterior degree. The code uses the
ordered basis `1, eta1, eta2, eta1 eta2`, with multiplication

```text
(x*y)[0] = x[0]y[0],
(x*y)[1] = x[0]y[1] + x[1]y[0],
(x*y)[2] = x[0]y[2] + x[2]y[0],
(x*y)[3] = x[0]y[3] + x[3]y[0] + x[1]y[2] - x[2]y[1].
```

The final minus sign is essential and is present. Opposite eigenvalues
in the symplectic Cartan give zero for an odd-length trace and twice the
sum of the six ordered products for an even-length trace. This is the
original fundamental trace, without a new trace normalization. Trace
products are multiplied in their native order, retaining their Koszul
signs. The last coordinate of each full product gives one linear
functional, with all single-trace and multitrace terms included.

The undifferentiated native differential on each letter is the signed sum
over the two complementary nonempty index subsets. In a
supercommutative algebra, the two orders cancel exactly. Scalar letters
have no such split. Thus evaluation kills `Q0` on every letter and, by
its graded derivation rule, on every universal trace polynomial. This is
an exact algebraic identity, not an inference from evaluations that
happen to vanish modulo a prime. The charge has zero dotted degree, so
there are no omitted derivative letters.

At length twelve and total flavour degree fourteen, the only possibilities
are two two-index letters or one three-index letter. Their assigned
exterior degree is exactly two. Extracting the top coefficient is therefore
compatible with every fermion component in the source. No physical
projection or quantum-page hypothesis is introduced.

The four fixed assignments can be lifted from their stored residues to
ordinary integers. Together with the fixed integer signed-hash image
functionals, they define an exact rational linear map before reduction
modulo 1000003. The projector denominators are invertible at this prime
as established in `PACKED_RANK_PROOF.md`. A nonzero 196-dimensional
minor is consequently a characteristic-zero rank lower bound. Modular
zeros, randomized coverage, and completeness of the generated identity
bank are not used as evidence for an upper bound.

## 3. Code controls and remaining computational requirement

`verify_augmented_cartan_conventions.py` extracts the actual small
evaluation/canonicalization functions without importing the expensive
native engine. Its independently implemented bit-mask exterior product
checked all 16 basis products. It also verified seven exact symbolic
letter cancellations over the integers, 168 assigned point/colour
cancellations, 2800 single-trace canonicalization cases, and 2401
two-trace Koszul-ordering cases. All passed. These are convention controls;
the general boundary-annihilation proof is the algebraic argument above.

The runtime source authenticates its own hash, the packed arithmetic hash,
both inherited checkpoint hashes, and the original source pins. Every
selected row is rebuilt from a literal rational Pfaffian identity and its
complete highest projection. Its complete differential is compressed only
after all terms have been retained. The four source functionals are then
appended to that same row. This is a single combined rank, not a sum of
separate ranks.

The decisive outstanding evidence is the actual nonzero order-196 minor,
together with independent reconstruction of its selected rational
identities, full image functionals, all four Cartan values, and determinant;
the order-115 boundary minor must likewise be independently certified.
This review does not award a score or certify an uncomputed minor. Once
these certificates pass, the criterion closes the finite incoming source
calculation while retaining all previously stated native completeness
assumptions and the separate requirements on the parent's outgoing maps.
