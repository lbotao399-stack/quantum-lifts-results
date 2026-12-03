# Exact Cartan conversion with identical pure-ghost spectators

This calculation preserves the repository's ordered trace basis, distinct
Cartan-plane basis, defining trace, and all multiplicity factorials. The
native code calls the pure generator `(1,1,0,0,0)`; it represents one copy
of the existing bilinear. No new normalization is introduced.

## The complete basis has a bounded nontrivial part

The required ordered quotient has native weight
`(p-2,p-2;2,2,2)`. Each trace contains an even positive number of first
jets, at most one ghost of each species, and any numbers of the three
scalar species consistent with the weight. Repetition of an odd trace
generator is zero. These are the consequences of the existing literal
adjacent-commutator homotopy.

A trace with no scalar is therefore precisely the pure bilinear. Every
other trace consumes at least one of the six scalar letters. Thus a basis
word consists of at most six scalar-bearing factors and an arbitrary
number of identical pure bilinears. `cartan.quotient_basis` enumerates the
former first and appends the number of pure factors fixed by the two
remaining ghost charges. It enumerates the whole quotient; it does not
restrict the number of trace factors.

## Candidate conversion

The old `orthogonal_glueball_cartan_basis.matrix` assigns the trace factors
to common Cartan planes by enumerating every set partition of their
**labelled occurrences**. A block with two ghosts of one species vanishes.
The old final coefficient is its native factor

```
2^(number of input traces)
* (-1)^((total first-jet length)/2)
* Koszul sign
* product_of_factorials_of_equal_output_blocks.
```

A pure-bilinear factor cannot share a plane with another factor carrying
any ghost. It cannot share a plane with another pure-bilinear factor.
Therefore every allowed old set partition is uniquely specified by:

1. A set partition of the at most six scalar-bearing factors.
2. A subset of the resulting blocks which contain no ghost.
3. An injective assignment of distinct labelled pure-bilinear factors to
   those selected blocks.
4. Every remaining pure-bilinear factor on its own plane.

If there are `m` pure factors and `k` selected scalar-only blocks, step3
has exactly

```
m * (m-1) * ... * (m-k+1)
```

choices. `cartan.row` uses precisely this falling factorial. It retains the
old factorial for every repeated final block. Moving an entire pure factor
past any other factor has no Koszul sign, since it has two odd letters;
moving it within a scalar-only block also contributes no sign. The sign
is consequently computed from the original ghost labels in the bounded
scalar-bearing core. This is a bijection of the old surviving summands,
with exactly their old coefficients.

## Independent conversion

`independent_cartan.coefficient` fixes every distinct scalar-bearing output
plane and assigns the input scalar-bearing trace factors to these planes.
It tracks their residual five-component weights and the Koszul sign of
the previously placed odd letters. At the end, a plane must have residual
weight zero or one pure bilinear. The remaining pure output planes also
need one bilinear each. The number of available pure factors must equal
this demand, and the assignment contributes exactly `m!`.

Equal output plane weights are still distinct positions in this checker.
The corresponding multiplicities therefore arise from its assignment
sum, independently of the candidate's set-partition and falling-factorial
calculation. The checker verifies every entry of the complete matrix.

The old and new complete matrices agreed in all 66,049 entries at each
of the published controls `p=6,7,8`. The independent plane-assignment
checker also agreed in all 66,049 entries at `p=6`. These controls are
development receipts; they do not replace the bijection or a complete
registered task.

## A necessary old computation with an exponential count

The old complete basis includes the word

```
Tr(phi_1^2) Tr(phi_2^2) Tr(phi_3^2) S^(p-2).
```

It has exactly `p+1` factors. The old implementation materializes and then
iterates over **all** set partitions of these labelled factors before
checking ghost overload. For every subset of the last `p` labels, place
that subset together with the first label in one block and leave all
other labels singleton. These `2^p` partitions are different. Thus this
single required old matrix row causes at least `2^p` loop iterations.

This lower bound concerns the fixed complete native reference in
`REFERENCE_AUDIT.md`. It is independent of whether that reference is
allowed to replace its terminal verification loop by its already known
universal homotopy theorem. It is not asserted as a lower bound for every
mathematically possible algorithm or for an unimplemented completion of
the historical Dot method.

The new candidate enumerates at most the set partitions of six objects,
and at most `2^6` subsets per partition. The independent checker has at
most six scalar-bearing planes and six scalar-bearing input factors.
Both algorithms retain the exact large factorials and the bit cost of
computing them; the reduction concerns the combinatorial enumeration.
