# Complete sorting transpose: spectator correction

Reviewer and implementation author: `/root/chaos_calibration`, 2026-12-11.

The inherited general claim about `NativeChain.inverse_tree_candidates` is
false for the even-trace branch. Its source remains unchanged at SHA256
`4f4af70e27ea775e8db0a980bc1a0e9e220f110fca60fe18c130a9abdf3db2fa`.
This note gives an exact counterexample and the complete replacement
implemented in `algorithms/higher_lifts_20261211/sorting_transpose.py`.

The earlier method note is preserved byte for byte in
`history/NEXT_PAGE_DUALITY_METHOD.before-spectator-correction.md`, SHA256
`105d49a9f1c3d1439638a390d9f7b25c3935e70775437937db531fdf04f1fed3`.
No old oracle, homotopy, accepted source primitive or active producer is
modified by this correction.

## Exact native counterexample

Use the existing scalar first jets and the existing mixed-ghost trace `S`.
The canonical first-jet source is

```text
Tr(phi0 phi1 phi0 phi1)
Tr(phi0 phi2 phi0 phi2)
Tr(phi1 phi1 phi2 phi2) S^6.
```

Its complete dotted-first weight is `(6,6;4,4,4)`. The canonical parent
with nonzero `tree_split` coefficient `-1` is

```text
Tr(phi0 phi0 phi1 phi1)
Tr(phi0 (0,0,(0,2)) phi2)
Tr(phi1 phi1 phi2 phi2) S^6.
```

The tuple `(0,0,(0,2))` is the repository's literal second jet with no
dotted slots and scalar slots zero and two. Both displayed canonicalization
signs are `+1`. Before the merge in the second trace, the forward algorithm
has sorted the first trace. The inherited inverse keeps that first spectator
fixed and returns two candidates, neither of which is the actual source.

`check_sorting_transpose.py` retains the full native source, parent, forward
homotopy, ordered section, both inherited candidates, corrected exact
transpose, source hashes and complete finite control matrices. The executable
receipt is `sorting-transpose-control.json`; no missing coefficient is
inferred from a sampled comparison.

## Why the active calculations are unaffected

In `orthogonal_odd_trace_primitive.primitive`, only the selected first odd
trace is reversed and merged. Every other trace is copied literally. The
tensor-natural primitive is a fixed sum of these single-trace operations,
with the already recorded dihedral and repeated-factor multiplicities. It
also leaves each spectator unchanged term by term. Therefore the present
first-image source calculation and the current grade-three primitive
transpose do not use the invalid even-branch assumption.

If every already processed spectator is a power of the pure mixed-ghost
bilinear `S`, each spectator has only one canonical native word with its
letter content. Sorting does not introduce a different spectator word.
The inherited active-trace-only inverse is consequently complete with
respect to spectator words in that restricted case. This observation does
not validate its claim for arbitrary mixed spectators or retrospectively
certify every use of the general oracle.

## Complete inverse: the odd-trace branch

A homotopy parent has exactly one second jet. An odd original active trace
has one more letter than that parent trace, so the parent's active trace
has even length. The primitive's spectators are unchanged.

The primitive uses the fixed schedule

```text
end = length-1, ..., 1;
slot = 0, ..., end-1;
swap the two letters at slot and slot+1.
```

It emits the merge before each permitted swap. Before any specified step,
the current trace is a known permutation of the original trace, independent
of the letter values. Enumerate every signed-dihedral presentation of the
canonical parent trace, every first-jet pair occurring with nonzero literal
`Q_letter` coefficient in its unique second jet, and every schedule step
at that jet position. Split the jet and invert that known permutation.
This includes the actual original trace for every emitted parent term.

The candidate source is then canonically ordered with its unchanged
spectators. Calling the complete forward `tree_split` enforces its actual
first-odd-trace choice and obtains the entire canonical coefficient.
Inverse candidates are not weighted by guessed orbit sizes.

## Complete inverse: the even-trace branch

Here every original trace has even length, and the parent's active trace
has odd length. An odd-length spectator therefore excludes this branch.
There are two sorts of emitted terms:

1. An inverted adjacent pair is merged before its ascending comparison
   swaps it.
2. After sorting the active trace, the first adjacent repeated odd letter
   is merged and the homotopy terminates.

For a specified merge position and parent presentation, split the second
jet into each literal first-jet pair. In the first case require the inverted
order, and invert every earlier comparator. The exact inverse of one
ascending comparator is:

| Current ordered output pair | Complete previous pairs |
|---|---|
| Distinct letters in ascending order | That order and its reverse |
| Equal letters | The same equal pair |
| Letters in descending order | None |

Repeatedly applying these exhaustive inverse steps gives every original
trace that reaches the specified pre-merge state. No permutation is
discarded by a magnitude, sample or support cutoff. In the second case,
require an ascending split trace and its first repeated odd pair, then
invert the entire sorting schedule. These are precisely the two branches
of the literal active-trace algorithm.

The spectator issue is separate. Before a merge in a later trace, every
earlier trace is already ascending. None can contain a repeated odd letter:
the algorithm would otherwise have terminated there before reaching the
active trace. Each later spectator remains its original canonical word.
Consequently every parent spectator is one of:

- An unchanged original canonical trace.
- An ascending trace with no repeated odd letter, obtained by sorting an
  earlier original canonical trace with the same complete letter content.

`possible_spectators` keeps the first option in every case. For every
ascending parent spectator without a repeated odd letter, it enumerates
all canonical native trace words with that content. For every other
spectator it keeps only the unchanged word. Their complete Cartesian
product includes all actual preceding and following spectator choices.
Canonical trace-factor ordering can change their positions; no position
is assumed in advance. The full forward evaluation determines the actual
order and discards candidates that do not emit the parent.

This establishes completeness independently of the finite controls:
take any nonzero forward parent term, identify its actual merge event,
undo the active prefix of comparisons, and choose the actual original
word of each already sorted or unchanged spectator. Every one of those
choices is present in the inverse construction. Canonicalization therefore
retains the original canonical source. The subsequent forward test removes
only sources whose full coefficient is exactly zero.

## Coefficients and repeated factors

The candidate set contains canonical basis words, not individual emission
events. If several events, trace positions, cyclic cuts or spectator
choices give the same source word, it is evaluated once by the unchanged
forward homotopy. Its complete parent coefficient includes all such events
with the original signs. This also retains repeated even-parity trace
factors and the exact cancellation of repeated odd-parity factors.
There is no additional multiplicity division, cochain averaging or
assumption that canonical sorting is covariant.

## Finite controls and remaining work

The control driver independently enumerates every permutation for each
declared finite trace-content catalog, canonically deduplicates the full
source basis, and constructs its complete forward homotopy matrix. It then
checks every inverse parent row against the replacement, including all
coefficients and zeros. Its catalogs include the full-weight counterexample,
two identical odd-length traces of even Grassmann parity, distinct odd
trace lengths, mixed dotted even traces, repeated-odd termination, repeated
odd-parity trace contents, and pure-bilinear spectators. Every source also
satisfies its literal classical homotopy identity.

These finite controls test the implementation; the preceding exhaustive
inverse-incidence argument supplies the general completeness proof. They
do not construct the SO(19) grade-four adjoint, solve its entire 59169-variable
homogeneous freedom, establish finite-relation descent, or evaluate the
remaining original-source pairing. Those complete calculations and their
independent reviews remain required.
