# Six complete length-eight classes

At ordinary rotation highest weight `(6,5,1,0,0)`, the exact classical
cohomology dimension is at least six. The six complete native cocycles
have independent Cartan images, witnessed by the integer determinant
`8358844170240`.

The [prospective registration](closed_eight_registration.json) fixes all
18 successive dotted-spin coupling recipes before evaluating any native
coefficient. The factors are three differentiated copies of
`Tr(c_(1,0) c_(0,1))` and one differentiated scalar–ghost trace
`Tr(phi_1 c_(1,0))` or `Tr(phi_1 c_(0,1))`. The sum of the added dotted
derivatives is four. Both scalar branches, every allowed intermediate
spin, and the symmetry of the three identical even two-letter factors
are included. These are complete trace polynomials, with all native
finite-colour relations retained.

Every trace is canonicalized independently by the two frozen literal
engines. The native classical splitting rule is authenticated and compared
on every occurring letter. Every differential and Cartan coefficient is
then checked by both literal engines. The complete classical and dotted
raising residuals vanish for every one of the eighteen candidate
polynomials. No finite-colour relation has to be discarded to obtain
these zero residuals.

The independent columns are one-based recipes `2,3,4,8,9,13`. Their
complete trace-term counts are `39,24,33,72,60,15`; the corresponding
Cartan term counts are `68,20,52,94,106,54`. The exact selected coefficient
matrix, with fully decoded ghost/scalar monomial labels in the receipt,
is

```
[-576, -144,   0,    0,  216,   0]
[-216, -108,   0,  -36,   90,   0]
[   0,    0,   0, -288, -144,   0]
[   0,    0,   0,  -72, -144,   0]
[   0,    0,   0, -252,   36, -36]
[ 144,    0, 240, -120,   48, -24]
```

Both integer Bareiss elimination and independent rational elimination
give

`determinant = 8358844170240`.

A [third independent coefficient calculation](../su3_native_continuation_20261213/review_constructive_minors.json)
reads the complete selected trace representatives and directly sums all
three-colour assignments with occupied exterior-coordinate matching. It
uses neither prior diagonal routine nor the saved Cartan polynomials.
It reproduces all 36 matrix entries and the same determinant by the exact
Leibniz permutation formula. The selected representatives contain 243
complete trace monomials in total.

Recipes `7,12,15,16` vanish already as complete trace polynomials.
Recipe `1` has 24 trace terms and zero Cartan image. Every zero or dependent
candidate remains in the [complete coefficient receipt](closed_eight.json);
none is suppressed after the independence test.

An incoming classical boundary has zero Cartan image. The six nonzero
independent images therefore represent six independent classical classes.
Together with complete native rank lower bounds `3820` into length eight
and `2180` out of length eight, they would give

`6006 - 3820 - 2180 = 6`,

and would prove Cartan injectivity on the entire length-eight cohomology.
The independent cocycles alone do not establish either of those two native
rank lower bounds. They imply that the outgoing classical map stacked with
Cartan has rank at least the witnessed outgoing rank plus six; a separate
native Cartan sweep is unnecessary once the complementary ranks saturate.

## Reproduction

From the repository root:

```sh
python -B algorithms/su3_remaining_orbits_20261213/closed_eight.py \
  --output /path/to/fresh-length-eight-coefficients.json
```

The output includes all eighteen complete representatives, all Cartan
polynomials, all selected row labels, every normalization divisor, both
exact determinant checks, and the immutable source and registration hashes.
No score changes follow from this unscored negative-map work.
