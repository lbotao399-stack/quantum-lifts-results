# Independent review of the cached native arithmetic

Reviewed against the unchanged tuple implementation, before accepting the
suffix replay. This review establishes equality of the arithmetic operations;
it does not by itself certify the 195-row rank statement.

## Scope and pinned inputs

`native_cached.py` SHA256:
`327ee0bd2d1770503b858ef59f13e190f8ce89d6a89f587975e1798698530060`.

The complete sector has native weight `(0,0,8,3,3)`, length 12, and prime
`1000003`. The first two nonnegative native charges are zero, so every letter
has `a=b=0`; this is a consequence of the complete charge sector, not a
restriction imposed on its cochains. The source is the existing
`sp4_quantum_checkpoint_20261204/extended-rank.json`, SHA256
`ab8de404a3630dd73018ce59cc57d170f1fa78cd34b5f5e11325bd1699b68938`.

The unchanged definitions used for comparison are
`native_solver_20261204/sp3_verify.py` (`canonical_literal`, `q_word_literal`),
`primitive_search_continuation_20261204/project_parent_highest_weight.py`
(`letter_action`, `apply`), and
`sp4_incoming_20261204/verify_packed_ranks.py` (`project`). The source and
differential use ordinary native tuples. No packed production canonicalizer,
projector or differential supplies these operations.

## Equality of the canonicalization

The original `canonical_literal` first canonicalizes each trace independently:
it enumerates its cyclic rotations and reversed cyclic rotations with the
original graded signs, returns zero upon a sign contradiction, and chooses the
least tuple. It then orders the trace factors, changing the sign for every
inversion of two odd traces and returning zero for a repeated identical odd
trace.

`one_trace(trace)` calls that unchanged function on the one-trace word. Thus its
sign and chosen trace coincide exactly with the corresponding first stage of
the original function. `canonical(word)` multiplies these signs and repeats
the same trace-factor stage. Its parity expression `(len(theta)+1)%2` equals
the original `odd(letter)` for every letter. The stored list of earlier odd
traces therefore detects exactly the same inversions and repeated odd factors.
Both implementations finally return `tuple(sorted(traces))`. This proves
equality on every native word, including words whose canonical value is zero.

## Equality of flavour action and projection

`flavour_word` visits each letter occurrence and calls the unchanged
`letter_action` with the same indices. It replaces that occurrence, applies the
canonicalization just proved equal, and sums the same integer coefficients.
Linearity gives equality of `flavour` with the original `apply` on every row.

`project` retains the original root order `(1,2,2)`, `(0,2,3)`, `(0,1,2)` and
the exact same alternating numerator, denominator accumulation, repeated
lowering, modular reductions, termination bound and highest-weight checks.
In this weight, each new denominator factor at order `k` is respectively
`k*(k+1)`, `k*(k+7)` or `k*(k+6)`. For the implemented range `1 <= k <= 14`,
all factors are nonzero modulo `1000003`. Each recursive intermediate row and
the final projected row therefore equal the unchanged implementation.

## Equality of the differential

In `q_word_literal`, setting the sector-forced `a=b=0` leaves only the zero
derivative split. The two nonempty-letter conditions then restrict the theta
split to `1 <= count < len(theta)`. These are exactly the splits enumerated by
`q_word`.

For every split, both functions use the same sign exponent:

```text
preceding + len(theta)
          + (len(first_theta)+1)*len(second_theta)
          + sum(i>j for i in first_theta for j in second_theta)
```

They insert the same ordered pair of letters and increment `preceding` by the
same original letter parity. Equality of canonicalization makes every term
identical. Summing over words and reducing modulo the prime gives the original
native `Q0` on the complete sector.

Every cache is keyed by the entire immutable input of its operation. Eviction
only recomputes the same value. The caches do not store producer output rows or
replace any algebraic operation by a known answer.

## Executed controls and limits

`arithmetic-controls.json` SHA256:
`1231a8bd0ba517026056f04ee1846821049691af3f13ed8753066bec23b79f2d`.
The executed controls cover all three Pfaffian contraction patterns, at source
indices 0, 6 and 11. They compare all 39,803 source/image coefficients with the
unchanged projector and native differential, separately compare the images
with `q_literal`, compare all six flavour actions, and compare every source
and image word's canonical value. All checks pass. These are complete
polynomial comparisons for those three controls, not a claim that all 195
polynomials were run through both implementations.

The unchanged reference receipt is retained byte-for-byte as
`reference-prefix.json`, SHA256
`a5e2cb0ac5593449fac90cb7f9ba065500c10fb1301ece749386e14bbcc1ba3f`.
It contains 35 completed rows. Final aggregation uses exactly indices 0--31
from that receipt and indices 32--194 from the separately pinned cached
suffix. The additional reference rows 32--34 remain available as overlapping
polynomial-digest controls. The reference interruption, including the absence
of exact final process accounting, is recorded separately in
`../independent/reference-run-interruption.json`.

Acceptance of the final rank still requires complete suffix reconstruction,
all 400 functionals for every row, authenticated disjoint coverage of all 195
rows, and the exact nonzero 195-by-195 minor. The Cartan-only normal form keeps
its separate existing proof and controls; it does not alter native cochains
or their differential. No performance gate or independent mathematical
derivation of the shared kernel is claimed by this caching review.
