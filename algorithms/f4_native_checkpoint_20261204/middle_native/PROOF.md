# Exact native trace opening in a compiled kernel

This is a different implementation of the already stated literal trace
contraction. It changes neither the native generators nor the labelled Taylor
slots, epsilon tensors, jet parity, or differential. Its interface evaluates
individual literal recipes. It asserts no invariant-bank completeness.

## Integer arithmetic and the unchanged input

The input is the pinned integral 52-generator representation on 26 dimensions,
SHA-256 `49ceb60f78e9ac681a1a7c627ebb90b14dfe17e5e773214fc4cc1dd95e6cc8e0`.
The wrapper uses precisely the original 20-by-52 seeded coefficient array.
Its first four rows supply the four even first jets. The twelve independent
odd coefficient rows are retained for generic source checks. No colour basis
change or division by an invariant form is performed.

Only the primes 1009 and 1013 are accepted. Matrix residues are stored in
unsigned 16-bit integers. Every matrix-product dot sum satisfies

```
26 * (1013 - 1)^2 = 26627744 < 2^32.
```

Every update reduces modulo the prime before reuse. Sparse contractions with
the original integral generators use signed 64-bit integers. Even if every
one of the 676 entries of an arbitrary signed-16-bit generator were nonzero,
the absolute sum would be at most

```
676 * 32768 * 1012 = 22416982016 < 2^63.
```

The actual pinned generator entries are much smaller. There is no floating
point arithmetic in the compiled kernel.

## Full Taylor alternation

The four epsilon columns have heights `(4,4,3,3)` and offsets `(0,4,8,11)`.
The recursive word cache is indexed by the complete Taylor-group prefix and
the exact remaining 14-bit label mask. Appending one first jet enumerates
every available label in its column. The sign is the parity of the number
of remaining labels in that column that are greater than the appended label.
This is exactly the final-letter recursion of the literal epsilon sum.

For multiple trace factors, `divide_rec` enumerates every column subset of
the required cardinality. Its sign counts every inversion from a label in
the first factor past a smaller label in the remaining factors. The disjoint
submasks are then contracted independently. No partition is sampled or
discarded; a zero spectator scalar merely contributes zero to the same sum.
The original recipe's additional epsilon sign is computed by the unchanged
label validator before entry into C++.

For a second jet, both available derivative labels are enumerated. Equal
labels vanish. Their ordering contributes the antisymmetric second-jet sign,
and removing their labels in reverse order contributes both epsilon-column
signs. The six ordered pairs are `(01,02,03,12,13,23)` in the unchanged native
order. For a first jet all four derivative labels are retained.

## Native output and classical action

After cyclically opening the marked occurrence, each of the six or four
coefficient matrices is contracted with every one of the 52 generators as
`trace(generator * coefficient_matrix)`. Thus a middle recipe has all 312
odd coefficients and an even opening has all 208 first-jet coefficients.
The contraction has no inverse Gram matrix and introduces no normalization.

`middle` opens the unique odd second jet. Its surrounding factors are even,
so the cyclic cut introduces no exterior sign. `terminal` sums the openings
at **all fourteen** original first-jet positions, including each spectator
factor in turn. This is the ordinary derivative of the complete scalar trace
polynomial. Its degree-fourteen Euler contraction is `14 * scalar`; the
scalar is independently evaluated and is never defined by division by 14.

`middle_action` applies the unchanged literal differential
`Q0 Y_ij = X_i X_j - X_j X_i`. It evaluates both resulting first-only trace
recipes with their literal signs, retaining all fourteen positions and all
52 colours. Therefore the returned terminal gradient is the derivative of
the complete classical image, and the returned scalar is its literal value.

`partial` performs the same full native opening on an exact submask. It is
used only as an additional control here. The sum of the prefix and opened
group counts must equal that submask's four column counts. This is a tensor
factor of the original epsilon sum, not a selection of physical colours.

## Caches and resource scope

Cache keys include every word prefix, exact mask and ordered spectator
sequence on which the value depends. A cache entry is never deleted during
recursion. Caches are cleared only after a completed top-level opening or
scalar call when the configured matrix-entry threshold is exceeded. This
threshold is a cache policy, not a claimed exact peak-memory bound; the
separate 2 GiB address-space limit covers all allocations and temporary work.
The threshold-one controls force eviction after every nontrivial opening.
Memoization and its removal have no mathematical effect.

## Decisive controls and limits

The registered finite suite compares every returned coordinate with the
published Python openings over both primes and two independent first-jet
assignments. It includes connected words, multiple even spectators, complete
terminal derivatives, complete differentiated middle images, forced cache
eviction and exact partial masks. Original scalar exterior evaluation gives
separate generic source/action checks. Selected original scalar derivative
coordinates are expanded independently of either opening recursion.

The implementations share the pinned generator input and the unchanged
literal slot-to-column validator. The C++ word recursion, mask divisions,
integer matrix products and sparse full-colour contractions are independent
of the Python opening implementation. Their shared conventions remain an
explicit limitation of the comparison; the earlier literal coordinate and
sign controls remain applicable.

These controls prove correctness of the tested arithmetic paths and support
the exact recursion proof. They are neither a fresh complete 3720-cochain
basis nor complete incoming/outgoing maps. They satisfy no performance gate
and earn zero score points.
