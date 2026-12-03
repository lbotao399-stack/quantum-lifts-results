# Candidate-free complete Sp quotient and uniform rank reduction

**Assessment after strict reference audit:** the fixed-weight rank-family
proposal earns **zero F-B08 credit**. The old public `Sp(4)` source-injectivity
and outgoing-minor theorem already supplies a complete quotient algorithm
whose cost is constant in the requested larger rank, apart from rank-input
arithmetic. Requiring extra full target tables to exclude that valid original
certificate would enlarge the frozen mathematical output. The `Sp(5)` frame
construction below is useful engineering, not a new asymptotic improvement
over every valid original method. The prospective scope is preserved without
alteration. The substantive remaining target is candidate-free completion
of the `Sp(3)` fixed panel task for F-B03.

## Scope and inherited inputs

The input is the gauge group `Sp(N)`, the complete native Taylor weight
`(3,3,5,0,0)`, centre length nine, and the request for its complete rational
fortuity quotient. Both neighbouring lengths eight and ten are included.
The first two weight entries are dotted Taylor degrees; the last three are
the odd-coordinate degrees. The existing level is `j=28`. Every distribution
of derivatives and every invariant trace is retained. This is the specified
highest-weight block, not every block at the same physical level.

The native letters, classical differential, graded trace convention and
symplectic character formula are the public runtime definitions pinned at
`082be7070d207e2cdecfd0a91b03d5e014fd303d`. The implementation reads source
definitions only. It does not read the archived omega, a target functional,
frame samples, a kernel, finite identities, minor selections or ranks.
Every run requires an empty task workspace and exports the exact source-file
hashes it used.

The existing quotient formula and the existing vanishing theorem at larger
Sp rank are attributed to
[`fortuitous_duals_20261123`](../fortuitous_duals_20261123/README.md), including
its complete-relation and rank-persistence packets. Neither the known omega
nor that known vanishing is a new physics discovery here. The new proposed
engineering construction is an executable rank reduction for the **whole
adjacent native complex**, with all basis generation, certificates and
verification inside each run. It does not earn the proposed structural gate.

## Complete formal generation

For each length, the letter-content recursion exhausts all nonnegative
dotted Taylor powers and all three odd-coordinate subsets with the prescribed
total weight. Every letter has positive total Taylor degree, so a letter in
a length-`L` word has degree at most `sum(weight)-L+1`. This is an exhaustive
finite bound, not a derivative cutoff chosen for the computation.

The native multitrace generator retains the graded cyclic and symplectic
reversal identities. For each invariant trace-shape block the program writes
every equation for the two flavour raising operators and the dotted raising
operator, and takes their exact integer nullspace. Each returned vector is
checked against every equation. The unchanged Taylor raising coefficient
is `a+1` for `(a,b,theta) -> (a+1,b-1,theta)`.

Trace generation is complete by the symplectic first fundamental theorem:
each adjoint colour index is a symmetric pair of defining indices. In a
complete invariant contraction, every such pair is a degree-two vertex.
The resulting contraction graph is a disjoint union of cycles, and each
cycle contracts to a matrix trace. Reversing a cycle gives precisely the
implemented trace-reversal sign. Permuting odd letters supplies the native
graded signs. Length-one traces vanish. There is no selected colour subspace.

The independent verifier checks the canonical signs and every raising
equation with a separate dihedral canonicalizer. It checks independence of
the generated formal vectors by nonzero minors, and their number against the
stable character dimension. A fresh complete native frame at stabilizing
rank supplies a second, finite-colour check of this trace-cover identification.

## Exact classical complex and full incoming coverage

Every predecessor and every centre vector is acted on by the native `Q0`.
The program checks `Q0^2=0` on every generated input. Nonzero modular minors
give rational lower bounds for both adjacent differential ranks. If their
sum equals the full formal centre dimension, nilpotence gives the opposite
bound. The two ranks are therefore exact over the rationals and the formal
centre cohomology vanishes. A run does not report a partial quotient if this
test fails.

The optimized formal rank calculation finds connected components of the
row/trace-coordinate incidence graph. No matrix entry joins distinct
components, so permutation of rows and columns makes the matrix block
diagonal. Its rank is the sum of the block ranks and the product of their
nonzero minor determinants is a nonzero global minor. No input direction is
discarded. The original dense implementation is retained as one reference
path; the inventory also includes the already-existing reduced-image native
reference path.

The optimized native frames also keep the full direct sum of jet-order/type
multidegrees. A letter has the tag `(a+b, len(theta))`; a word has the complete
multiset of these tags. Every raising operator preserves that multiset.
Independent rescaling of each full letter-type alphabet separates its
polynomial multidegrees, so a finite-colour identity cannot mix different
tags. The character Weyl sum is recomputed for **each** complete multidegree.
Every nonzero block has its own freshly generated saturated frame; a block
with character dimension zero is zero by that exact character calculation.
Their entire direct sum is retained. Classical images which contain several
multidegrees are evaluated in all corresponding blocks and concatenated.
No trace shape, colour component, correction direction or nonzero block is
selected away. This reduces native frame and relation costs while preserving
an injective coordinate map on the whole original cochain space.

Let `I` denote the complete kernel of the existing formal-to-finite trace
specialization in the centre degree. Exact formal acyclicity gives

```
im Q0 on all formal predecessors = ker Q0 on the entire formal centre;
dim(ker Q0 intersect I) = dim I - rank(Q0 restricted to I);
rank of the complete finite incoming map
    = rank of the formal incoming map - dim I + rank(Q0 restricted to I).
```

This identity covers every predecessor and every finite-colour relation,
including predecessors which are dependent after specialization. It is the
reason the optimized path can avoid a redundant native evaluation of all
incoming images. The complete predecessor basis and its exact formal action
remain in the exported certificate.

## Native finite-colour frames and rational identities

Each frame assigns small integer symplectic matrices to **every** native
letter and every exterior component. All entries lie between `-2` and `2`.
The full symplectic matrix identity is checked before evaluation. Complete
matrix multiplication and exterior multiplication evaluate the actual trace
words. No Cartan restriction or colour projector is used.

For each of lengths eight, nine and ten the program independently computes
the exact symplectic character multiplicity, then obtains a nonzero minor
of that full size from native trace evaluations. The retained coordinates
are therefore injective on the entire rational finite-colour space. All
sample points and minor indices are generated during that run and exported.
The solver never treats a selected rectangular minor as an a priori basis.

The centre-frame kernel is reconstructed as rational coefficient rows whose
free-coordinate block is the identity. Rational reconstruction is a search,
not a proof. After denominators are cleared, every proposed relation is
evaluated on the same complete integer frame at successive primes. If a
relation has coefficient absolute sum `B`, total length `L`, exterior degree
`d`, and defining colour dimension `2N`, each integer coordinate has bound

```
absolute value <= B * d! * (4N)^L.
```

There are at most `d!` assignments of the fixed exterior variables and at
most `(2N)^L` matrix-index choices across the trace factors; every matrix
entry has absolute value at most two. Once the product of distinct primes
exceeds twice this bound, zero residues prove exact integer zeros. Injectivity
of the complete frame then proves literal finite-colour identities.
Independence of the free-coordinate block and the full character difference
prove that **all** centre identities have been obtained.

The native evaluator is checked against the separate dense NumPy exterior
implementation. The decisive verifier reconstructs every complete frame
minor and repeats every bounded-CRT zero-coordinate check.

## Candidate-free representatives and detectors

The complete formal outgoing image has a generated basis. Its native image
is evaluated in the complete following-degree frame. Row elimination finds
**every** native relation among those formal image vectors. These relations
give finite closed candidates; their joint space is quotiented by `Q0(I)`
using the complete rational centre-identity basis. The first independent
directions of that quotient are chosen deterministically. No coefficient
of the previously known omega enters this process.

Candidate coefficients are rationally reconstructed with additional primes
as needed. Their literal derivatives are then proved zero in the finite
target by the same complete-frame bounded-CRT procedure. All failed rational
reconstruction attempts remain in the proof record.

A rational dual system is solved on the complete formal derivative
coordinates. Each detector annihilates `Q0(I)` and pairs to the corresponding
generated representative derivative with the identity matrix. These exact
rational pairings are rechecked on every identity and every representative.
Changing a formal lift adds an element of `I`; a finite boundary lifts to a
formal boundary plus an element of `I`. Thus the detectors descend to the
full finite fortuity quotient.

The incoming-rank identity above and the native outgoing minor give a
cohomology upper bound. The generated closed representatives and separating
duals give the same lower bound. Equality proves the complete rational
cohomology dimension and the complete fortuity quotient. Formal acyclicity
shows that the universal closed image is zero in this fixed centre degree.
The representatives retain the native trace convention. They need not equal
the archived omega term by term, because an unseeded solver is allowed to
choose a different representative of the same one-dimensional quotient.

## Stabilization of the complete adjacent complex

For a defining symplectic vector space `V`, the adjoint is `Sym^2 V`. Repeated
Pieri multiplication by the two-box row adds one horizontal two-box strip
per tensor factor. A horizontal strip can add at most one new row. Therefore
every general-linear-group summand of `(Sym^2 V)^tensor L` has at most `L`
rows.

A Schur module contains a symplectic invariant exactly when all of its
columns have even lengths, with multiplicity one, provided that its number
of rows does not exceed the defining dimension. Hence no invariant summand
in the complete adjoint tensor space is removed when `2N >= L`.
Symmetrization of repeated bosonic letters, antisymmetrization of repeated
fermionic letters, and every flavour/dotted highest-weight equation commute
with the colour action. They preserve this stabilization statement.

All three adjacent lengths satisfy `L <= 10`, so `N=5` is sufficient
simultaneously. The program checks the resulting character dimensions and
regenerates complete, injective native `Sp(5)` frames in **each** larger-rank
run. It does not import a saved `Sp(5)` certificate. In particular, source
injectivity at `Sp(4)` alone is not used to certify the full length-ten space.

Embed the fixed symplectic vector space into the first five symplectic pairs
of the requested `Sp(N)` space. In the corresponding ordered decomposition,
the matrices have the form `diag(A,0)`. Direct block multiplication gives

```
diag(A,0) diag(B,0) = diag(AB,0);
tr(diag(A,0)) = tr(A);
[diag(A,0),diag(B,0)] = diag([A,B],0).
```

Thus every trace word, every graded contraction and the complete classical
differential restricts to the regenerated `Sp(5)` calculation. The full
character equality and the injective frame show that this restriction loses
no invariant direction at any of the three lengths. The verifier checks the
dimension inequalities and these symbolic block identities; it never
allocates a `2N`-dimensional array in the optimized large-rank path.

This proves correctness of the whole-complex algorithm for every integer
`N>=5`; the finite-rank pipeline handles `N=3,4` with all finite identities.
The prospective new complete computational controls are `N=6,7`. No new
`Sp(1)` computation is part of either path.

## Restricted operation comparison and why it earns no structural credit

The fixed original native evaluator explicitly constructs dense
`2N`-by-`2N` matrices for each letter assignment. Already one scalar
assignment writes at least `4N^2` matrix entries before any trace is
evaluated. The same lower bound applies to its storage allocation. These
are actual operations in the original `Frame(..., group='Sp')` path, not a
loose upper estimate or an unmeasured timeout.

In the new large-rank path, the charge window, three formal complexes,
character calculations at rank five, matrix size ten, primes, finite frames,
eliminations, exact certificates and their complete verification are
independent of the requested rank. They are all regenerated inside the run.
All generated rational coefficients and integer coordinate bounds have
fixed sizes because the degree window is fixed. Reading and emitting the
binary rank, checking `2N>=10`, and recording the symbolic embedding require
only polynomially many bit operations in the bit length of `N`. Therefore
the complete new algorithm, including its verifier, has a fixed constant
cost plus `poly(log N)`, whereas the fixed literal native reference requires
at least `4N^2` entry writes and `4N^2` stored entries.

This comparison concerns one literal native evaluator. It does **not**
establish an improvement over the fastest valid original complete-quotient
method. The public `rank_persistence/sp4_outgoing_rank.py` and its proof
already allow a regenerated fixed `Sp(4)` outgoing witness and source
injectivity to settle every `N>=4`, with constant work plus rank-input cost.
That proof covers all omitted directions required by the fixed quotient
task, even though it need not provide a basis for the entire larger-rank
length-ten cochain space. Consequently the stronger adjacent-table output
above cannot be imposed on the old reference to manufacture a cost gap.

F-B08 therefore remains unearned by this route. The three-panel tenfold and
hundredfold tests separately require a frozen inventory of every valid
original reference, three complete cold runs per implementation, the fastest
original median and simultaneous process-tree accounting. No speed ratio is
inferred from the restricted comparison or from development runs.
