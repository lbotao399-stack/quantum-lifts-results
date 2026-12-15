# Exact native source convolution: independent algebra review

Reviewer: `/root`, GPT-6 Astra Pro, 2026-12-11.

This accepts the arithmetic substitution implemented by the source versions
below. A complete first-image calculation, an authenticated continuation
boundary, and the complete first-image verifier remain separate obligations.

| Source | SHA256 |
|---|---|
| `source_convolution_native.cpp` | `517be5cf1b9157a2dc3d601a34e74d2846a9e7e2ea34b238d9c0d417991bf368` |
| `source_convolution_native.py` | `5b90c28aec08a7e18f04dc58f0f0815ebf0a814f8192203c3f7cb7254e416494` |
| `probe_native_convolution.py` | `929cd6989d4b786dfb1e4c236cf024faceefee3b837ca35c8cfb694b87309bc0` |

## Complete coefficient algebra

The original source polynomial has six exterior-marker bits, nine scalar
exponents encoded in radix eight, no separately marked-path bits, and bulk
degree at most two. The source has scalar determinant degree five, 25 native
letters and Pfaffian degree 23. The adapter validates these fixed source
parameters before replacing the per-instance `mul` method.

Every ordered pair of terms from the two input dictionaries is retained in
the native loop. It is discarded precisely when the original `compatible`
function discards it: exterior masks intersect, the sum of bulk degrees
exceeds two, or the complete scalar-code sum is absent from the original
divisor set. No scalar carry is masked before this membership check.

For a bit in the right exterior mask, the original sign counts the set bits
strictly above it in the left mask. The native `negative_exterior` function
computes that same count, by the same bit positions, modulo two. The merged
mask is the bitwise union. The unused marked-path coordinate stays exactly
zero. Thus the native term key and sign agree for every admissible input pair.

The native result key places the bulk degree in bits 0--1, the six exterior
bits in bits 2--7, and the complete scalar code above bit 7. These fields are
disjoint and the encoding is injective on the validated domain. The sum of
two scalar codes fits unsigned 64-bit arithmetic. The context retains the
exact supplied divisor set. Hash-table iteration order cannot change an
accepted exact sum; overflow aborts without returning a polynomial.

## Exact rational and signed-integer representation

Python first takes the positive least common denominator of each complete
input polynomial. Multiplying each rational coefficient by its respective
denominator produces the exact signed integer passed to the native function.
After the full convolution, division by the product of the two denominators
recovers the original rational coefficient. Empty polynomials use denominator
one and give the empty product dictionary.

The low limb is the residue modulo `2^64`; the high limb is the signed floor
quotient by `2^64`. Their reconstruction `high * 2^64 + low` is exact throughout
the full signed 128-bit interval. The product `high * 2^64` and the subsequent
addition both lie in that interval. On output, subtracting the nonnegative
low residue leaves precisely the signed multiple of `2^64`, also in range.
Its quotient fits signed 64 bits. This covers the negative endpoint and
negative values with a nonzero low limb.

Python rejects an input outside signed 128 bits. Native multiplication,
exterior-sign negation, and coefficient addition use checked compiler
builtins. Any overflow returns a null output and zero count with an error;
the wrapper raises before accepting coefficients. The accepted-result proof
does not rely on a guessed global coefficient bound.

The compiler semantics are documented in the primary
[GCC integer-overflow builtin reference](https://gcc.gnu.org/onlinedocs/gcc/Integer-Overflow-Builtins.html).
That documentation specifies arithmetic followed by a representability
check, including defined behavior when the mathematical result does not fit.

## Source scope preserved

The native trace polynomials, cyclic/reversal factors, tensor-natural source
primitive, spectator binomial expansion, determinant contraction and repeated
trace factorials remain the original Python operations. The adapter changes
only exact polynomial multiplication. It neither transforms a cochain nor
removes a native coefficient or correction direction.

The context is used sequentially by one source evaluator. Its returned row
buffer belongs to that context and is copied into Python before the next
call. The wrapper destroys the context explicitly. Native allocation errors
also return an error without an accepted polynomial.

## Executed normalization control

The fixed heavy-window control has receipt SHA256
`6317d9445e002c4d2cc16df6fbdf1e52ccc913823c609e0a298b01d9c004259a`.
It reproduces all 50 prescribed parent source coefficients. Every one of
17,831 intervening full polynomial dictionaries is compared with the original
Python rational multiplication. The comparison covers 7,425,703 input pairs
and 1,015,115 output entries, with zero coefficient discrepancies.

The twelve separate controls retain the positive and negative signed-128
endpoints, a negative value with a nonzero low limb, unequal rational
denominators, the exterior sign, a repeated odd marker, excessive bulk degree,
an empty polynomial, and explicit input/product/sign/sum overflow refusals.

On those same calls the original Python multiplication used 10,992,243,497
processor nanoseconds. The complete adapter used 4,998,036,423, including
packing and rational restoration; its native kernel alone used 776,724,328.
These are kernel-control measurements. They establish no end-to-end speed
ratio, resource-budget trial, higher differential or scoring milestone.

The finite control checks normalization. The term-by-term argument above
establishes equality for every successfully evaluated polynomial in the
declared source domain. A later cache layer, source version or continuation
must receive its own provenance and review.

## Separately reviewed packing cache

The additional wrapper `source_convolution_cached.py` has SHA256
`5a7ca476a4f7ed34441718a4b5e9c21d61d8359f6483c9737202655edddf80af`.
Its separate control runner `probe_cached_convolution.py` has SHA256
`c3a44a19d1ff395407bbfb8c4c9279240cb128edcc5da3ec1dfa9b5f82782261`.
Both retain the checked native kernel and original wrapper above unchanged.

Each packed-input cache entry retains a strong reference to the actual
dictionary and an immutable snapshot of every key, numerator and denominator.
Reuse first checks object identity, equal cardinality, presence of every saved
key, and equality of every saved rational numerator and denominator. Equal
cardinality plus complete saved-key membership proves equality of the key
sets. The value checks then prove equality of the entire input polynomial.
Changing a coefficient or replacing a key invalidates the entry. A strong
reference also prevents object-address reuse. Eviction only discards a cached
representation and changes no coefficient. The cache retains at most 1024
entries; this entry count alone is not a total-memory bound.

For an output divisible by its positive common denominator, the wrapper
returns the exact Python integer quotient. Otherwise it returns `Fraction`.
The native caller chain uses addition, multiplication, exact numerator and
denominator attributes, and a final `Fraction` construction. Python integers
support these operations with denominator one, so this representation change
preserves all downstream source coefficients.

The cached heavy-window receipt has SHA256
`8b1a8138a6d101cd0316bc37bc12c805f04e01f6dec90fa607f0b300667ccfb6`.
All 50 source coefficients and all 17831 full convolutions agree with the
original Python calculation. The thirteen controls additionally demonstrate
successful cache reuse and rejection of both value and key-set mutations.
The fixed 1000-source-coefficient receipt has SHA256
`0f551abfeef678e267d1f0dc6cd9525c6db7f746d826805dc0469063821428a2`;
all 1000 coefficients agree, with no overflow or source mismatch. That larger
control does not separately recompute every internal Python convolution.

On the identical heavy-window calls, the complete cached adapter used
3721963635 processor nanoseconds and the Python reference used 10672694745.
The separate fixed-prefix run used 61310 convolutions over 19249976 input
pairs and restored 2865114 output entries. Its cache had 80108 hits and 42512
misses. These measurements do not establish an end-to-end performance gate.
