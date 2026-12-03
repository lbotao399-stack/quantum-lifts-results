# Prospective structural-reduction proposal

Status: **feasibility draft; no F-B08 credit, no new task results, no timed
comparison, and no committed prospective trial are asserted.** The fixed
gate is `research-roadmap/unified/source-tests.json`, entry `F-B08`.

## Proposed family and exact output

Use the existing glueball power `p`, with `p >= 6`, gauge group
`SO(p+5)`, target `S^p`, native charge `(p,p;0,0,0)`, and native level `j=6p`.
For even defining dimension retain the complete colour-reflection-even
sector, as in the accepted SO12 control. The required output remains the
complete native nonzero third-differential certificate: leading source,
all chain corrections, all lower-page target ambiguities, characteristic-zero
verification, and explicit higher-kernel exclusions in the entire applicable
W=1 complex. No new source, trace, or kernel normalization is allowed.

| Role | Defining dimension | Power | Level |
|---|---:|---:|---:|
| Frozen panel member | 11 | 6 | 36 |
| Proposed new task | 14 | 9 | 54 |
| Proposed new task | 15 | 10 | 60 |

SO12 at power7 and SO13 at power8 are already public. They may be development
controls but do not qualify as the two newly certified harder tasks.
Nothing in this draft asserts that the proposed leading source succeeds
for either new task. A failed construction must remain recorded.

The output can use the already accepted factored native differential-operator
prescription for a source/correction polynomial, but cannot replace the
complete target quotient or an ambiguity calculation with selected probes.

## The structural opportunity

The first target of a third-order chain has six scalar letters. In its
complete stable classical quotient each ordered trace has even length and
contains each odd gaugino species at most once. Thus at most six trace
factors contain a scalar. All other nonzero trace factors are precisely
`S`. After removing these `S` spectators, only finitely many trace products
remain, independently of `p`. This is a statement about the entire quotient,
not just a flavour-singlet sample.

The two lower adjoints and the third backward quantum step have bounded
active trace support for the same reason. The native W=1 quantum term acts
on a second scalar jet and a scalar first jet. A pure `S` spectator cannot
be an active input. A backward step can absorb only a bounded number of
spectators. A fixed three-step path therefore has a bounded active core.
Native homotopy sorting acts on that core because `S` is already sorted
and has even parity.

The current reference still enumerates every pure-gaugino cyclic trace
before producing terminal homotopy columns. The proposed algorithm would
replace this exhaustive list by the exact adjacent-commutator homotopy
and its universal telescoping proof, while keeping the same complete
terminal conclusion. This terminal change alone is insufficient for the
gate: finite relations, source coefficients, lower adjoints, and verifier
costs also require polynomial bounds and an executable complete treatment.

## Complete finite relations: a bounded-defect reduction

The orthogonal second fundamental theorem generates all reflection-even
relations by antisymmetrization of `p+6` vector endpoints in each of two
sets. Remove those determinant edges. Every remaining component is an
open path or closed cycle of adjoint letters.

At the complete second-adjoint weight `(p-2,p-2;2,2,2)`, the number of
letters is `2p+2`, and the number of ordinary edges is

```
(2p+2) - ((p+5)+1) = p-4.
```

For either odd gaugino species there are three single-path endpoint types.
Identical odd single paths cannot repeat. There are therefore at most six
single ghost paths. A nonsingle path uses one fewer ordinary edge than
letters; a cycle uses as many ordinary edges as letters. Comparing the
maximum possible ghost count with the required count gives exactly

```
6 + 2(p-4) - 2(p-2) = 2.
```

Each pure two-ghost path consumes zero of this difference. Every longer
path, every scalar occurring in a nonsingle path, every closed component,
or an omitted single-ghost slot consumes a nonnegative part of it. A path
of length at least three consumes at least its length minus two; a closed
component of length at least two consumes at least two. Consequently all
components other than pure two-ghost paths have uniformly bounded size.
All six scalar letters remain explicitly included.

There are ten repeatable two-ghost path species in the native auxiliary
2-by-2 matrix description: three for two plus ghosts, three for two minus
ghosts, and four for a mixed pair. The symmetric/antisymmetric colour path
is paired with the appropriate identity/traceless auxiliary matrix;
those transpose signs must be verified from the native graded convention.
After choosing the finite exceptional core, the unbounded data are just
ten occupation counts with a linear total and dotted-weight constraint.
Their number is bounded by `(p+6)^10`. This supplies a polynomial complete
spanning set, without an expensive partition-character calculation.

The preceding two lower weights are even simpler. Their maximal ghost
counts are strictly below the required counts:

```
grade 0: 6 + 2((2p)-(p+6)) = 2p-6 < 2p;
grade 1: 6 + 2((2p+1)-(p+6)) = 2p-4 < 2p-2.
```

They contain no finite relations in the entire balanced weight. At grade2,
the corrected second adjoint must annihilate **every** generator in the
complete bounded-defect spanning set. The implementation may verify that
as a polynomial coefficient identity, but may not substitute a random
sample or the old limited path inventory.

## Reference lower bound

`terminal_native.py` explicitly calls
`multitraces_with_content(tuple(sorted(GHOSTS*power)))` and checks every
nonzero orthogonal word. In particular it processes nonzero aperiodic,
non-reflection-fixed single traces with `p` ghosts of each species.

There are `binomial(2p,p)` balanced binary words. The number discarded for
proper periods is less than `2p*2^p`. The union of all reflection-fixed words
has at most `4p*2^p` members. A dihedral orbit has at most `4p` elements.
Since `binomial(2p,p) >= 4^p/(2p+1)`, for `p >= 16` the number of guaranteed
nonzero trace orbits is at least

```
(4^p/(2p+1) - 6p*2^p)/(4p)
    >= 4^p/(8p(2p+1)).
```

The second inequality follows from `12p(2p+1) <= 2^p` at `p=16` and the
monotone ratio thereafter. Each processed word costs at least one operation
and has a nonempty exact verification obligation. Thus this is a lower bound
on the complete reference work even before the source, relation, arithmetic,
and certificate-output costs are added. It is not a reference timeout or a
comparison between two upper bounds.

This only establishes a useful comparison if the frozen reference really
requires that enumeration. The prospective registration must inventory all
valid original references and resolve whether an existing universally
compressed certificate already supersedes it. No deliberately slow
reference may be selected.

## Proposed polynomial implementation and remaining proof obligations

1. Keep original scalar determinant differential of order3 and the original
   double-ghost marker coefficient for `p-6` double paths. Generate the
   scalar invariant from its raising equations, as in the panel constructor.
2. Store bounded active trace cores with an explicit `S` exponent. Implement
   all native signs and trace orientation exactly. Derive the spectator
   coefficient by finite marker extraction, not a fit in rank or power.
3. Enumerate every bounded-defect relation core and every permitted bulk
   occupation. Replace distinct labels of identical even paths by a divided
   power count with its exact factorial; preserve the original normalization.
4. Solve the complete ordered first-image equality over the rationals and
   check the corrected adjoint on the complete relation spanning set.
5. Provide an independent implementation of the decisive relation/adjoint
   operations, plus the universal terminal homotopy certificate.

There are a constant number of active cores and at most polynomially many
bulk occupation vectors. Rational coefficients come from factorials of
order at most a constant times `p`, bounded-degree source marker extraction,
and exact linear algebra on the stabilized ordered quotient. Their bit
length is polynomial in `p`; this must be made explicit in the finished
proof, including determinants and complete certificate verification. A
polynomial upper bound divided by the displayed exponential lower bound
tends to zero. This draft **does not yet supply the executable complete
relation generator, a finalized explicit total-work upper bound, or either
new certificate** and therefore does not pass F-B08.

## Prospective-registration boundary

Before a new result or benchmark run, freeze: this family, the two held-out
tasks, every reference and its admissible inputs, exact output requirements,
the complete new source version, independent verifier, resource accounting,
and failure log. The existing source hashes inspected in this feasibility
phase are listed in `reference-source-hashes.json`. No p9/p10 answer has
been computed or read by this agent during this phase.
