# Complete candidate-free SU(3) primitive quotient

The native task is the unchanged level30 grading
`theta=(3,0,0)`, `dotted=(4,4)`, length7, dotted spin0 and
colour conjugation−1. Adjacent lengths6,7,8 are complete. The ordinary
native Taylor letters, defining trace and differential are unchanged.

## Complete spaces and relations

The generator enumerates every allowed content and every oriented graded
multitrace. It solves the entire dotted raising kernel and the colour
conjugation equations. Independent symmetric-group characters give

| Length | Formal dimension | Native SU3 dimension | Full finite relation dimension |
|---|---:|---:|---:|
|6|2091|1169|922|
|7|4991|1896|3095|
|8|6609|1588|5021|

The sum of the last column is9038. Every finite relation is present in the
coordinate oracle: a nonbasis formal row minus its complete rational
expansion in the selected finite basis. Native integer evaluation minors
saturate the full character dimension in each preserved jet-type block.
Thus each evaluation frame is injective on the entire required finite
space, and its rational kernel is exactly the full finite-colour ideal.

Both complete formal differentials are constructed by differentiating
every source polynomial and solving in the complete target basis. Each
solution is checked against the full oriented polynomial, including the
conjugate half omitted only during the triangular solve. The finite maps
are then checked on every formal source row. No finite relation or
homogeneous correction direction is discarded.

The optimized arithmetic clears denominators computed during that run.
Before an integer CSR product, the largest left row sum of absolute values
times the largest right entry is proved less than2^63. This bounds every
partial sum, not only its final value. Rational coefficients are restored
exactly. No numeric rank is used as a characteristic-zero upper bound.

`Q0^2=0` is checked before taking traces, on every allowed generating
letter in the free associative algebra. The square of an odd derivation
is an even derivation, so this proves nilpotence on every cochain, including
all complete spaces above. Full map compositions are also checked exactly.

## Full classical quotient

The finite incoming matrix has a nonzero rank825 minor. A newly constructed
basis of344 rational row relations gives its matching upper bound:

```
1169 - 344 = 825.
```

Every one of these344 relations is multiplied against every column of the
entire1896-column incoming matrix. Distinct free rows with identity
coefficients prove their independence over the rationals. Modular rational
reconstruction supplies only candidate coefficients; the full exact
integer product is the acceptance check. The successful integer bound is
319613582327616000, below2^63. Both failed smaller-modulus reconstructions
are retained in the certificate.

A nonzero rank1037 outgoing minor and859 independently closed vectors give
matching lower and upper bounds. Therefore

```
1896 - 1037 = 859,
859 - 825 = 34.
```

The complete stable graviton enumeration gives447 recipes in dotted
weight(4,4),361 in(5,3), and86 generated dotted-singlet combinations. Their
actual native polynomials are differentiated and checked for closure.
Every constituent recipe has at least two positive-length factors; no
archived33-product table is supplied.

Elimination constructs a primitive representative outside the incoming
and generated-product span. A rational dual is then solved on the whole
1896-dimensional finite space. It annihilates every incoming column and
all86 generated products, and pairs to one on the generated representative.
That pairing fixes a dual coordinate; it does not change the native
operator or supercharge normalization.

## Every proper-product channel

The proper-factor driver generates all charge-conserving splits and equal
dotted-spin couplings. Tracelessness reduces every proper factorization
of total length7 to2+5 or3+4 after grouping factors. It newly computes
114 complete adjacent native differential matrices for112 factor sectors
in56 pair channels. Both factors have nonzero cohomology in26 channels.
For every relevant parity channel, exact graviton lower bounds equal
the full-character minus adjacent-rank upper bounds. The seeds are
`2026120400 + 1009*position` in the newly enumerated matrix list; no old
minor, row selection, kernel or rank is read.

The opposite-colour-parity channels need an additional argument. They
are not silently omitted. `su3_cartan.py` expands the87 freshly generated
closed polynomials (86 products and the representative) on
`diag(x_letter,y_letter,-x_letter-y_letter)`, preserving the graded signs.
It constructs the full3638-monomial image and a34-dimensional integer
minor with determinant

```
-83383646364863947959756355951461285466182464028561708794461028352000.
```

The complete native cohomology has dimension34, so this proves its Cartan
restriction injective. On diagonal letters, colour conjugation equals
`(-1)^length`. A factor of the other parity has zero Cartan image, as does
any product containing it. Since that product is a cycle in the complete
target, injectivity makes it a boundary. This covers the parity channels
not included in the112 selected factors, including products of two
opposite-parity factors whose total parity is the requested one.

Consequently the proper-product span is exactly

```
858 - 825 = 33,
34 - 33 = 1.
```

## Fortuity and all relation freedom

The formal outgoing map has a nonzero rank3348 minor. Incoming formal
boundaries together with the86 generated products give1643 independent
exact cycles. Their sum is4991, proving the full formal kernel and image
dimensions over the rationals. The complete finite image of that kernel
has rank858; its upper bound follows from the exact nonzero dual above.

The complete relation calculation is therefore

```
4991 - 1896 = 3095,
1643 - 858 = 785,
3095 - 785 = 2310,
3095 + 859 - 1643 = 2311,
2311 - 2310 = 1.
```

The generator's full stable derivative is printed as a combination of the
complete target relation basis. It cannot be the derivative of a source
relation: subtracting that relation would give a stable cycle with the same
finite image, contradicting the exact dual. No relation subspace is replaced
by a sampled or selected subset.

## Independent verification

The separate literal polynomial verifier reconstructs all12224 operator
terms and39829 derivative terms, checks raising and lowering, and verifies
the full1588-coordinate target residual. It checks all1169 incoming
annihilations and all86 proper-product annihilations.

A different NumPy exterior/colour evaluator reconstructs every873523 entry
of all54 native minors. The production evaluator is C++.

The Cartan checker imports neither the construction algebra nor the Cartan
generator. It propagates bounded commuting exponents and exterior masks
one letter at a time, independently reconstructing every1156 entry of
the34-by34 Cartan minor and its exact integer determinant.

This reconstructs the already known primitive class without a supplied
answer. It is a complete-solver result for F-B03, not a new-family claim.
The development runs are not the frozen paired benchmark required for
F-B04 or L-C06. No performance point is claimed.
