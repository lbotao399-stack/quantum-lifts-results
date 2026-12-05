# Generic primitive and quantum proof route for a symplectic discovery

Date: 2026-12-05, Asia/Shanghai.

This is a parameterized proof and a complete task inventory. `N` is the
existing rank in `Sp(N)=USp(2N)`, with `N>=3`; all other notation is that
of the existing Sp(4) primitive audit and the manuscript. No rank-five
dimension, identity, rank, or candidate was computed. Every numerical
task named below belongs inside a later complete discovery trial.

The conditional input is an actually constructed nonzero fortuitous
quotient in the companion block

```text
dotted-first weight = (3,3,2N-1,0,0),
Y = 2N+3,
total coordinate degree = 2N+5.
```

Neither one-dimensionality nor existence is assumed as an output. The
flow below explains the additional certificates if the complete quotient
is one-dimensional and selects the parent module described in section 2.

## 1. Uniform exclusion of every proper product

### First finite identities and their complete leading projection

The symplectic second fundamental theorem generates relations among
fundamental invariant contractions by antisymmetrizing `2N+2` ports.
An adjoint matrix is its symmetric two-index tensor after multiplication
by the original symplectic form. Selecting both ports on one adjoint
slot kills the antisymmetrization. Therefore a nonzero trace identity
requires at least `2N+2` adjoint slots. There are no finite trace
identities at smaller letter length, for any homogeneous jet alphabet.

At length exactly `2N+2`, a nonzero generator selects one port of every
adjoint slot. The remaining ports form a fixed perfect matching. Expand
the Pfaffian and superpose each Pfaffian matching with that fixed
matching. Their alternating cycles give the native trace factors.

There are exactly

```text
(2N+2)! / (2^(N+1) * (N+1)!)
```

matchings in the multilinear domain. The matching coincident with the
fixed matching is the unique term with `N+1` two-letter traces. Its
coefficient is one in the existing minimal-Pfaffian convention. Every
other matching has at most `N` traces. Thus the leading pair-trace
projection sends each polarized identity to its distinct matching
monomial.

Completeness is supplied by the second fundamental theorem: at this
minimal slot degree no generator with a repeated selected slot survives,
and no multiplying nonconstant tensor can occur. Hence these generators
span the entire first-identity module. Distinct leading pair-matchings
are a basis before specializing letters, so the projection is an
isomorphism of the complete permutation modules.

This statement must be made before specializing the alphabet. Exact
polarization and the graded symmetric-group projection in characteristic
zero preserve the isomorphism for arbitrary even and odd native jets.
Some specialized odd pair-products can vanish; their corresponding
projected relation vanishes as well. No new relation with zero leading
projection is created. The argument is not restricted to all-linear
letters or a single coordinate degree.

The old Sp(4) `PRIMITIVE_EXCLUSION.md` proves this module statement at
its first identity degree and uses the same literal coefficient rule.
The present argument states its natural multilinear extension explicitly.
It relies on the full second fundamental theorem, not on an unsaturated
sample of Pfaffian recipes.

### Finite closure through length `2N+1` is stable closure

`Q0` preserves the number of traces. Every nonconstant symplectic
invariant trace factor has length at least two. A cochain of length
`2N+1` therefore has at most `N` trace factors, as does its complete
differential. If that differential is a finite identity, it lies in
the first identity space at length `2N+2`. Its `N+1`-trace projection
is zero, so the injective leading projection proves the differential
itself is zero universally.

At smaller length the same conclusion follows from the absence of
outgoing identities. There are also no source or incoming identities
through length `2N+1`. Thus finite and stable classical cohomology
agree at all these lengths and all native charges.

In a proper product of total length `2N+3`, every factor has length
at least two and at most `2N+1`. Every closed factor consequently has
a stable closed lift. Their product is stable. Products of three or
more factors satisfy the same bound without any extra case.

**Result:** every proper product in a length-`2N+3` parent or companion
sector is in the stable specialization image. An exact fortuity
separator therefore annihilates the entire proper-product span. No
enumeration of selected factor representatives replaces this proof.

## 2. Complete covariant module selection

Use the same polynomial `GL(2|3)` tensor category and suspension signs
as the accepted Sp(4) primitive proof. Its characteristic-zero
semisimplicity and super Schur--Weyl input are retained. The even
highest weight of the companion is dotted `(3,3)` and flavour
`(2N-1,0,0)`. The branching rule adds a vertical strip of `2N-1`
boxes to `(3,3)`. There are exactly three coordinate diagrams:

| Complete coordinate diagram | Odd-first highest native weight, dotted-first order | Native quadratic Casimir |
|---|---|---:|
| `(3,3,1 repeated 2N-1 times)` | `(0,0,2N+1,2,2)` | `3-4N^2-4N` |
| `(4,3,1 repeated 2N-2 times)` | `(1,0,2N,2,2)` | `9-4N^2` |
| `(4,4,1 repeated 2N-3 times)` | `(1,1,2N-1,2,2)` | `11-4N^2+4N` |

Each occurs once in this branching. The Casimir is the existing
`-(total coordinate degree) + 2*(sum of box contents)`. The three
content sums expand as

```text
3 - (2+3+...+2N) = 4-2N^2-N,
6 - (2+3+...+(2N-1)) = 7-2N^2+N,
8 - (2+3+...+(2N-2)) = 8-2N^2+3N.
```

Inserting total degree `2N+5` gives precisely the three displayed
Casimirs. Their successive differences are `4N+6` and `4N+2`, both
nonzero throughout the stated domain.

The Casimir can be tested on the complete connecting identity quotient:
the connecting map is equivariant. Apply the full native matrix-unit
Casimir to the identity defect and pair with its exact quotient dual.
Also verify the quotient's one-dimensionality. This determines the
actual cohomology module without forming a large Casimir image of the
full companion cochain. No target Casimir value may be supplied as an
assumed answer.

If the third row is selected, its odd-first highest line is the proposed
parent `(1,1,2N-1,2,2)_(2N+3)`. The registered sequence of four odd
actions has zero-based flavour/dotted labels

```text
(1, plus), (1, minus), (2, plus), (2, minus).
```

Use the already corrected suspension convention. These actions are
classical derivations, preserve finite identities, and commute in the
graded sense with `Q0`. Apply them to the actual companion or its
connecting defect and independently verify a nonzero reverse return
in the complete one-dimensional quotient. Its coefficient is to be
calculated, not copied from the Sp(4) value.

The primitive separator on the parent is the pullback of the companion
separator by the complete reverse action. The connecting-quotient
detector itself is pulled back by the full `Q0`. This annihilates all
finite identities and classical boundaries. The nonzero return proves
that it detects the transported parent and annihilates the joint
stable/proper-product span. The actual rational preimage and explicit
parent remain required for the scientific certificate.

## 3. Exhaustive descendant predecessor inventory

The native residual algebra and the relative gauge-compensation proof
are exactly those in the existing primitive audit. Its positive
generators are the six positive-energy linear odd generators, the
three odd translations and two even translations, together with
compact linear generators. PBW ordering reduces a composite
descendant to a linear descendant or a final one of the five
translations. Commutators with linear generators remain in the same
translation module; no extra coordinate-change generators are added.

For the third diagram in section 2, the odd-first highest line has
the least possible even-coordinate occupation within that irreducible
module. It is a lowest-energy line for the positive linear odd
actions. Linear descendants therefore have zero projection to it.
This uses the actual Casimir/module certificate, not just a few
vanishing lowering operations on one representative.

Tensoring a translation predecessor with the coordinate superspace
adds exactly one box. Removing every removable corner from
`(4,4,1 repeated 2N-3 times)` gives exactly two admissible predecessor
diagrams:

| Complete predecessor coordinate diagram | Odd-first highest weight in dotted-first order |
|---|---|
| `(4,3,1 repeated 2N-3 times)` | `(1,0,2N-1,2,2)` |
| `(4,4,1 repeated 2N-4 times)` | `(1,1,2N-2,2,2)` |

Both have coordinate degree `2N+4` and source length `2N+3`. Their
source consists of exactly one quadratic Taylor letter and all other
letters linear. Their outgoing length-`2N+4` identity spaces contain
only linear letters and have zero outgoing `Q0`.

For **each** of these two complete covariant multiplicity blocks the
required identity-complex decision is

```text
rank(Q0 on source identities)
  + rank(universal Cartan on terminal identities)
  = dim(complete terminal identity space).
```

All ranks must have exact characteristic-zero certificates. Universal
Cartan annihilates identity boundaries, so equality proves that the
connecting quotient is zero. The odd source length has zero stable
cohomology by `REVIEW_STABLE_REVERSAL.md`. Thus the complete finite
predecessor cohomology is zero and every translation descendant into
the parent is a boundary.

The source and target dimensions must be computed independently from
complete permutation characters. For the terminal space transpose
the adjoint-slot diagram to the coordinate diagram. For the source
branch off the one quadratic adjoint slot, transpose the remaining
linear slots, and apply the full two-box symmetric Pieri sum. These
are the parameterized versions of the existing representation
inventory, not Euler-characteristic estimates of cohomology.

An implementation may instead certify vanishing in an entire even
highest-weight predecessor sector containing the needed covariant
module. That stronger result is sufficient if complete. A nonzero
class in an unrelated module of the larger sector is not evidence
for a descendant of the parent; then the complete covariant
restriction or exact Casimir projection is necessary.

If either predecessor quotient is nonzero, the zero shortcut fails.
The full translation image of that quotient must be calculated and
included jointly in the parent quotient. No isolated channel may be
discarded to retain a primitive claim.

## 4. Generic quantum tasks after a primitive class is found

The complete original charge shift gives these and only these tasks:

| Required decision | Native flavour-first block | Length |
|---|---|---:|
| Entire positive incoming source | `(2N,3,3;0,0)` | `2N+3` |
| First outgoing residual target | `(2N-2,1,1;2,2)` | `2N+3` |
| Second outgoing residual target | `(2N-3,0,0;3,3)` | `2N+2` |

The first two have odd length. Their stable cohomology vanishes
uniformly. Complete zero identity quotients therefore prove their
finite acyclicity, with no full formal cochain matrices. An unsaturated
identity rank is unknown and must not be called zero.

The last target has even length. Its finite cohomology need not vanish.
Its entire Cartan injectivity suffices, under the separately pinned
quantum Cartan-image theorem. There are two complete generic methods:

1. Construct the full finite `Q0`/actual-rank Cartan joint minor and
   reach the exact boundary-codimension upper bound.
2. Compute its exact finite cohomology dimension by the identity
   complexes and stable character as in section 5. Generate explicit
   universally closed multigraviton cycles, project into the complete
   declared even highest-weight sector, and prove their actual-rank
   Cartan evaluations have that many independent directions. These
   are independent cohomology classes because Cartan annihilates
   every finite classical boundary. Reaching the full cohomology
   dimension proves injectivity on that entire space.

The second method need not construct a complete finite cochain basis,
but it must generate enough actual closed cycles and evaluate at the
actual rank. Universal Cartan coordinates cannot substitute for these
finite evaluations. If it does not saturate, the actual quantum
equations with every allowed kernel and homogeneous correction
remain the fallback.

## 5. Complete finite cohomology dimension using identity maps

The exact long sequence gives the finite cohomology as the surviving
stable image plus its fortuitous quotient. Stable Cartan injectivity
identifies the rank of the map from identity cohomology to stable
cohomology as

```text
rank(Q0, universal Cartan on I_Y) - rank(Q0 on I_Y).
```

The fortuitous quotient dimension is

```text
dim I_(Y+1) - rank(Q0, universal Cartan on I_(Y+1))
  - rank(Q0 on I_Y).
```

Adding the surviving stable image cancels the last rank exactly:

```text
dim H_Y(C/I)
  = dim H_Y(C) + dim I_(Y+1)
    - rank(Q0, universal Cartan on I_Y)
    - rank(Q0, universal Cartan on I_(Y+1)).
```

All three characters and both joint ranks refer to complete matching
native highest-weight spaces. An unsaturated modular lower rank does
not justify equality. Exact reconstruction and full coefficient
checks, or independently matching upper bounds, are required.

## 6. Trial completion checklist

Before disclosure, freeze the generic engine, theorem inputs, complete
verification code, resource runner, and novelty/equivalence procedure.
The preserved pretrial history and explicit fresh-attempt rule are in
`REVIEW_QUANTUM_AND_TRIAL.md`.

Inside the timed attempt, all of the following must finish:

1. Complete source/target identity characters and exact connecting
   quotient in the disclosed discovery window.
2. Rational connecting representative, closure, non-exactness and
   fortuity separator, with full native coefficient verification.
3. Actual Casimir/module selection, four odd transports, exact nonzero
   reverse pairing and explicit parent.
4. Complete proper-product theorem application and both translation
   predecessor decisions, or the full nonzero descendant quotient
   when zero does not hold.
5. Semantic old-family novelty review against the frozen public
   inventory. A parameterized charge pattern is not an existence
   theorem, but a proved identification with an accepted family must
   be respected; domain splitting cannot create novelty.
6. Both odd quantum-sector decisions and complete finite Cartan
   injectivity of the even residual target, or a complete quantum
   fallback with all lower pages and correction freedoms.
7. Independent decisive reconstruction, all required exact receipts,
   and complete wall/CPU/memory/disk accounting within the unchanged
   3600-second trial boundary.

This list identifies an algorithmically coherent route. It does not
promise that a future new target satisfies the zero criteria or that
its full execution fits the budget. Every failed attempt stays in the
record; no partial scientific certificate earns the three-point gate.
