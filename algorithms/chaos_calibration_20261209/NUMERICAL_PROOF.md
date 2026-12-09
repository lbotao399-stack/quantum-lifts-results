# Exact statistical design and the fixed numerical fallback

The matrix generator and numerical inclusion proof in
`algorithms/chaos_calibration_20261204` remain authenticated inputs. Sections
1–4 and 6 of that original numerical proof apply without changing the matrix,
normalization, complete level sequence or symmetry controls. Its section 5
used a five-percent error threshold; the following exact tests implement the
unchanged scientific one-percent false-positive and ninety-percent power
requirements.

## Exact fixed-sample decisions

For the structured references, the last accepted false-positive count satisfies

\[
40\sum_{j=0}^{292}\binom{32768}{j}99^{32768-j}
\le 100^{32768},
\qquad
40\sum_{j=0}^{293}\binom{32768}{j}99^{32768-j}
>100^{32768}.
\]

For the random references, the last accepted missed-reference count satisfies

\[
40\sum_{j=0}^{37}\binom{512}{j}9^{512-j}
\le10^{512},
\qquad
40\sum_{j=0}^{38}\binom{512}{j}9^{512-j}
>10^{512}.
\]

Each sum runs over integer error counts from zero to its stated limit. Lower
binomial tails decrease as the underlying error probability increases. Thus
these are one-sided tests at significance `1/40`; the union bound gives
simultaneous confidence coverage at least `19/20`. Only the independent matrix
trials enter the binomial denominators.

`binomial.py` computes successive integer terms by exact division.
`independent_statistics.py` independently uses integer binomial coefficients,
Horner evaluation and one terminal power. Both retain the complete numerator
and denominator of the observed tests. `DESIGN.json` contains the full exact
integers for both accepted and rejected boundary counts, before new samples.

## Disjoint seeds without weakening the original finite-ensemble claim

The old book has 256 distinct seeds. Each new draw is independent and uniform,
with replacement, on the other `2^256-256` seeds. Rejecting only membership in
this fixed old set preserves independence; duplicates among new draws are
retained.

For any classification event, removing the fixed old set changes its
probability by at most `256/(2^256-256)`. Coupling each independent Bernoulli
trial bounds the change of any event on all trials by at most

```text
32768*256/(2^256-256)  for the false-positive test,
512*256/(2^256-256)    for the missed-reference test.
```

The implementation requires the ordinary exact lower tail **plus** this
correction to be at most `1/40`. At the two accepted boundary counts, this is
checked by multiplying positive integer denominators. For example, the first
test verifies

\[
40\left[
 (2^{256}-256)\sum_{j=0}^{292}\binom{32768}{j}99^{32768-j}
 +32768\cdot256\cdot100^{32768}
\right]
\le (2^{256}-256)100^{32768}.
\]

The second substitutes `512`, `37`, `9` and `10` in the corresponding places.
Both corrections leave the maximal accepted integer counts unchanged. The
tests therefore control the original full uniform-seed ensembles as well as
the explicitly sampled disjoint domain. This argument works for any fixed
excluded seed set and uses no assertion that SHA256 words are independent.

The old 128+128 trial could not have passed the required false-positive test
for any observed outcome: even zero errors satisfy

\[
40\,99^{128}>100^{128}.
\]

Its retained one-error result also fails. It contributes no previously valid
acceptance event under the unchanged criterion. The new test has exactly one
prospective fixed sample, two fixed tests and no outcome-selected retry.

## Exact full-eigensystem fallback

The original outward numerical routine bounds all entries of the residual and
the orthogonality defect. For the large fixed trial, rare close levels can make
those conservative enclosures overlap even when the complete returned
eigensystem is accurate. The registered fallback refines only those error
bounds. It is triggered solely by failure of the original complete ordering
or positive-gap/statistic-width requirement. A threshold intersection alone
continues to count as an error and triggers no refinement.

Every matrix entry, eigenvalue and eigenvector entry is an exact dyadic value.
Scale the complete arrays to integers, compute all 16384 residual entries and
all 16384 orthogonality entries, and sum their squares exactly. Division by the
squared common denominators gives the exact two squared Frobenius norms.

For each squared norm, choose the least nonnegative integer whose square,
divided by `2^240`, is at least that squared norm. Dividing that integer by
`2^120` is an outward rational square-root bound. The complete integer
numerators, squared norms and denominator power are retained in the record.
The independent check verifies both the upper inequality and minimality of
the numerator.

The spectral norm is bounded by the Frobenius norm. Consequently the original
polar/Weyl proof remains valid with these refined full residual and defect
bounds. The matrix row-norm bound is inherited from the outward routine and
also independently compared with the exact rational row sums. The largest
centered eigenvalue is evaluated exactly. Their resulting rational bound on
every eigenvalue is rounded upward to binary64, and every interval endpoint is
rounded outward. The independent verifier checks that the stored bound is at
least the exact rational expression required by the original proof.

Every original level remains present. If the new intervals still overlap, or
the original ratio-width requirement still fails, the entire experiment fails.
There is no replacement matrix, changed precision target, selected window or
altered statistical threshold after seeing the outcome.

The production fallback uses FLINT integer matrix arithmetic. A separate
reviewer recomputes every fallback residual and orthogonality entry with
ordinary Python integer dot products and compares the complete squared norms.
This arithmetic shares neither the production fallback nor its matrix kernel.
It deliberately shares the frozen input generator and binary64 eigenvector
constructor; those dependencies are reported rather than called independent.
All fallback generation and review costs count toward the experiment budget.

## Complete data, fixed controls and resource failure

The standard-library verifier independently decodes every complete record and
repeats all 4193280 ratio calculations as rational inequalities. Both full
independent trial denominators, all failed labels, all input seed hashes and
every record-chunk hash are checked. The separate numerical review covers all
eight fixed control residual and orthogonality matrices, all 254 symmetry
edges, every triggered fallback, and the exact complete two-state physical
determinant with roots `40,112`.

Numerical ambiguity intersecting the threshold counts as an error. Numerical
certificate failure, missing data, budget exhaustion or an interrupted run
fails the complete experiment. Such a failure cannot be repaired by dropping
trials, selecting another seed book or enlarging the denominator. Reproduction
of identical immutable inputs supplies no additional independent statistical
trial. The archived failed experiment and its full same-evidence comparison
remain part of the public history.
