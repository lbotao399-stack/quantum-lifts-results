# Exact coupled determinant-word row assembly

Canonical main is still **76/100**. The original complete native
30117-coordinate problem, both old homogeneous freedoms and both
composed compatibility rows remain mandatory.

## Completed actual local calculation

The previously launched [run 49257786131](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49257786131)
completed successfully. It is not just the first nonzero RHS row:
all 2704 ordered pairs were evaluated, with 22 weight-compatible
rows, 1587 distinct old words and 20 nonzero RHS rows. All five
old directions admit particular local exterior-cube witnesses.
The complete native split has 2652 pivots on 22100 coordinates;
its 19448 free coordinates remain unconstrained. All 13520
literal residual checks passed. The five witnesses have respectively
0,19,19,19,19 nonzero cube coefficients. The archived receipt is
[artifact 16737052516](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49257786131/artifacts/16737052516),
with ZIP SHA-256
`4a120bba2c02babe4a3af11e0577afdf976e77b844482481c5d0f967871787eb`.
The job independently regenerated each weight-compatible fan
and the entire local predecessor condition. This does not certify a
straightened or globally invariant solution.

## Literal row dictionary without projections

For three colour vectors a,b,c, write p(a,b,c) for their alternating
determinant in three formal scalar flavour slots. The determinant
factors commute. For degree two and degree three in these factors
we use the complete standard monomials: internally increasing
colour triples, placed in lexicographic order, whose rows are
weakly increasing across the triples. This is a coordinate system
for the actual determinant products, not a restriction on the
native scalar cochains.

Here is a direct proof of the algorithm. If neighbouring sorted
triples A,B are not componentwise ordered, let r be the first
position at which A[r]>B[r], counting positions from zero.
Alternating the concatenation of A[r:] and B[:r+1] over its
four slots gives zero in three flavour dimensions. Keep the other
two colour slots fixed. Group the terms according to which
3-r entries of the four-slot list are put into A. Each term occurs
with the same factorial multiplicity, and its shuffle sign is
the parity of the number of chosen indices greater than unchosen
indices. The original term has coefficient +1 after dividing the
common multiplicity. Thus it is the negative signed sum of all
other terms. Internally reorder and discard a determinant only when
two of its actual arguments coincide. Every nonzero other term
has its sorted first triple lexicographically smaller than A:
some element of B[:r+1], strictly smaller than A[r], has
entered its tail. Sorting all commuting determinant factors
preserves strict decrease of the sorted list. The recursion
terminates on the entire finite degree-two or degree-three
domain, without dropping any colour.

To verify independence, expand each determinant in a generic
three-by-52 matrix. Order polynomial monomials by the sorted
lists of (flavour row, colour) entries, lexicographically.
The smallest monomial of a determinant product is its diagonal
product, with coefficient one: minimizing the row-zero colours
forces the minimum colour in every factor, and then minimizing
row-one colours forces the second. For a standard monomial the
three rows are sorted, so its diagonal polynomial monomial
determines the three triples uniquely. Distinct standard monomials
have distinct smallest terms and are linearly independent.
Together with the explicit recursion this establishes a complete
faithful coordinate dictionary, with all determinant straightening
relations retained. This argument is valid for all 52 colours,
not just the small arithmetic controls.

The exact classical matter row for marked pair (a,b) and
spectator product p(X)p(Y) in the old numerator convention is

```
p(X) p(Y) sum_{p<q} delta[a,p,q] p(p,q,b).
```

Here delta is the original metric split numerator (4K* in the
previous local receipt). Internal signs and repeated colours in the
last determinant are evaluated before the complete straightening.
Its RHS is four times the old five-column integral fan numerator.
Using the same standard coordinate dictionary for *every* row
means that cross-spectator cancellations are genuine row
identities, not independent new unknowns. Ghost spectators are
unchanged. This is compatible with the complete invariant
coordinate construction in PR22, and can also be used directly
as a literal full-equation residual evaluator.

## Executed arithmetic and independent replay

[standard_monomials.py](standard_monomials.py) was executed
locally using integer arithmetic. All products of two or three
determinants on six colours were expanded independently as
polynomials in 18 entries, with every coefficient compared:

| Degree | All products | Nonstandard products | Standard products | Nonzero polynomial terms checked |
|---:|---:|---:|---:|---:|
| 2 | 210 | 35 | 175 | 6990 |
| 3 | 1540 | 560 | 980 | 250560 |

All 1750 products and 257550 nonzero polynomial terms agree,
with equality of the complete sparse coefficient dictionaries
including zero cancellations. The distinct leading terms were
also checked in every standard product. These controls are
independent of the F4 colour bracket, and the proof above
extends the dictionary to the entire native domain.

[ACTUAL_COUPLED_ROWS.py](ACTUAL_COUPLED_ROWS.py) now reuses the
successful local artifact rather than rerunning its old-input
reconstruction. It independently rebuilds the original metric
split, compares every previous local witness on all 2704 rows,
and constructs the full literal canonical row dictionary for
four spectator products with the same actual ghost words.
Three new products are chosen by a deterministic minimum
weight-displacement rule and obey the exact four-colour relation

```
p(z,A,B)p(z,C,D) - p(z,A,C)p(z,B,D) + p(z,A,D)p(z,B,C) = 0.
```

Every native split product is independently expanded in generic
matrix entries, and the relation is checked on all 2704
ordered pair rows. The three actual new old-function RHS blocks
are evaluated with all seven active scalar positions and all
five old columns, with independent fan recombination. All
weight-incompatible rows are retained as proved literal zeros.
The script then performs a single exact rational row elimination
on the combined 10816 equations, retaining all incident
standard monomial columns and all five old coefficients. It
checks every original row on each returned witness; any old
compatibility equations are recorded. No homogeneous kernel is
declared zero by the full problem.

The [new workflow 49278476695](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49278476695)
has started but has not completed at this checkpoint. The coupled
native outcome, additional RHS values and residuals are not
asserted yet. The 120-minute workflow cap is for this
unrestricted follow-up, not a change to any registered Pro
benchmark. The earlier local result, the local polynomial
control and this new coupled attempt are distinct artifacts.

Reproduce the polynomial check:

```sh
python3 -B algorithms/f4_spectator_syzygy_20261213/standard_monomials.py
```

Reproduce the coupled attempt with the two authenticated
downloaded artifacts:

```sh
python3 -B algorithms/f4_spectator_syzygy_20261213/ACTUAL_COUPLED_ROWS.py --packet /tmp/old-packet --local /tmp/local-block-receipt.json --work /tmp/f4-coupled
```

The full ghost and gauge equations, all other spectator products,
the complete differentiated-scalar equations and the global
compatibility rows remain unresolved. A local necessary condition
on the old five coefficients would not, by itself, prove a
nonzero induced third differential. A complete local solution
would not prove zero. This attempt is a concrete shared-row
assembly and coupled consistency test, not another isolated
dimension or a claim of measured speedup. The already settled
SU3 second-order window on PR22 is not duplicated. No score,
gate, resource policy or ledger change.
