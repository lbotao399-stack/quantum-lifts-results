# Sp(4) incoming completion and nonzero formal parent survival

Date: 2026-12-05, Asia/Shanghai.

**The complete possible incoming source is acyclic.** Together with the
separately certified outgoing completion, the published parent of weight
`(7,2,2;1,1)` and length 11 represents a nonzero class over both formal power
series and the Laurent field. Its class is not annihilated by any positive
power of `hbar`. The conclusion retains the existing full-kernel,
equivariance and pagewise Cartan-image assumptions.

Notation is unchanged from the preceding packets: `C` is the complete
universal trace complex, `I` its Sp(4) identity subcomplex, `C/I` the native
finite-colour complex, and subscripts are letter lengths. `Q0` is the
classical differential and `Q1,Q2,...` are the full perturbative coefficients.
`O0,O1,O2` are the parent's correction coefficients. `X_r` denotes a primitive
coefficient as in the existing quantum-ring theorem audit. Weights below list
flavours before dotted degrees. No normalization is changed.

## 1. Exact ranks in the complete incoming channel

All spaces in this section have weight `(8,3,3;0,0)`. The complete inherited
dimensions and universal ranks are

```text
dim C11 = 9521,
rank(Q0 : C10 -> C11) = 3767,
rank(Q0 : C11 -> C12) = 5754,
3767 + 5754 = 9521,

dim I10 = 16,
dim I11 = 132,
dim I12 = 311,
dim (C/I)11 = 9389.
```

Consequently `H11(C)=0`. The independently verified length-ten identity
action has rank 16. Nilpotence therefore bounds the next identity action by

```text
rank(Q0 : I11 -> I12) <= 132 - 16 = 116.
```

The new order-116 native image minor has determinant **877617 modulo
1000003**, establishing the matching rational lower bound. Hence

```text
rank(Q0 : I11 -> I12) = 116,
dim ker(Q0 : I11 -> I12) = 132 - 116 = 16.
```

Every universal length-eleven cycle is a universal boundary. Therefore

```text
dim(im(Q0 : C10 -> C11) intersect I11) = 16,
rank finite incoming = 3767 - 16 = 3751.
```

The combined map on `I12` uses 384 linear functionals of its complete `Q0`
image and 16 universal Cartan evaluations at rank six. Its order-195 minor
has determinant **919103 modulo 1000003**. Every universal boundary is in
the kernel of this map: nilpotence kills its `Q0` image, and universal Cartan
restriction kills its classical differential. Thus

```text
dim(im(Q0 : C11 -> C12) intersect I12) <= 311 - 195 = 116.
```

The same intersection contains the 116-dimensional space `Q0(I11)`. Both
bounds coincide, giving

```text
im(Q0 : C11 -> C12) intersect I12 = Q0(I11),

rank finite outgoing = 5754 - 116 = 5638,

dim H11(C/I) = 9389 - 3751 - 5638 = 0.
```

The combined rank is also exactly 195, because its kernel already contains
the 116 independent identity boundaries and `195+116=311`.

This argument does **not** call 195 the rank of `Q0` alone and does not claim
`H12(I)=0`. The relevant exact-sequence term is the kernel of
`H12(I) -> H12(C)`, as derived in
[`EXACT_SEQUENCE_AND_FATE.md`](EXACT_SEQUENCE_AND_FATE.md).

## 2. Decisive independent reconstruction

The independent replays reconstruct every selected source and its entire
native image, then compare every one of the 400 functionals per row.
These complete polynomial reconstructions and functional comparisons are over
the declared prime. The literal
identity recipes and rational highest-weight projector have denominators
invertible modulo this prime. Nonzero modular minors therefore give rational
lower bounds; the complete dimensions and exact subcomplex identities supply
the matching upper bounds.

| Complete checked quantity | Count |
|---|---:|
| Selected native identity rows | 195 |
| Full source coefficient positions | 4,614,471 |
| Full image coefficient positions | 3,941,062 |
| `Q0` image functionals | 74,880 |
| Universal Cartan functionals | 3,120 |
| Independently recomputed minor order | 195 |

The unchanged reference supplies indices `[0,32)`, the retained serial cached
run supplies `[32,42)`, and three independently completed ranges supply
`[42,93)`, `[93,144)`, `[144,195)`. The reference additionally retains rows
32--34; their complete source/image polynomial digests agree with the cached
replay. The final aggregation authenticates exact disjoint coverage, all
recipes, code/input pins and receipt hashes.

The separate final reviewer imports none of the producer, cached-native or
aggregation implementations. It checks the provenance again and recomputes
the full minor with fraction-free modular elimination. This gives the same
determinant 919103. Its CPU time is 890005934 nanoseconds. The archived
interrupted preliminary runs remain explicitly incomplete, with their final
CPU-accounting limitations preserved.

Evidence:

- [Independent boundary-rank review](boundary-rank116-review.json) and
  [complete integer packet comparison](integer-packet-comparison.json).
- [Complete combined-rank replay](../independent_fast/complete-rank195.json).
- [Independent final assembly and determinant review](augmented-assembly-review.json).
- [Cached arithmetic proof and review](../independent_fast/CACHED_NATIVE_REVIEW.md)
  and [disjoint transport review](../independent_fast/PARALLEL_REVIEW.md).
- [Independent length-ten identity action](../../sp4_quantum_checkpoint_20261204/I10_INDEPENDENT_REVIEW.md).

## 3. All admissible incoming and outgoing orders

The parent has native weight `(7,2,2;1,1)` and length 11. The registered
incoming source of order `r` has dotted degrees `(1-r,1-r)`. Nonnegative
native derivative counts permit only `r=1`. Its complete source is exactly
the length-eleven channel `(8,3,3;0,0)` just proved acyclic. Every incoming
order at least two is absent.

The [complete outgoing packet](../../sp4_outgoing_20261204/README.md) separately
establishes the following equations, with all first-correction homogeneous
freedom retained:

```text
Q0 O0 = 0,
Q0 O1 + Q1 O0 = 0,
Q0 O2 + Q1 O1 + Q2 O0 = 0.
```

The correction coefficients have the complete native gradings

```text
O0: (7,2,2;1,1), length 11,
O1: (6,1,1;2,2), length 10,
O2: (5,0,0;3,3), length 9.
```

The first residual target is acyclic:
`13035-10491-2544=0`. The second has classical cohomology dimension
`1451-1198-227=26`, with injective Cartan restriction. The existing
pagewise Cartan-image theorem therefore removes the second outgoing
obstruction, including the effect of every allowed homogeneous addition
to `O1`.

At every order `r>=3`, the flavour entries `2-r` are negative. There are no
correction or residual cochains of those charges. Consequently

```text
Q(O0 + hbar O1 + hbar^2 O2) = 0
```

is a finite full formal completion under the stated full-kernel assumptions.
This is an exact existence statement; explicit coefficient arrays for `O1`
and `O2` are not supplied by the outgoing packet and are not asserted here.

## 4. Finite filtration and Laurent non-exactness

The relevant conserved grading is already fixed by the source and outgoing
registrations. Its native components satisfy

```text
first flavour degree + n_+ = 8,
second flavour degree + n_+ = 3,
third flavour degree + n_+ = 3,
n_+ = n_-,
0 <= n_+ = n_- <= 3.
```

Each of these four native Taylor sectors is finite-dimensional. The native
Taylor filtration is therefore bounded. `Q0` preserves it and `Q_r` raises
it by `r`. Over the Laurent field, this finite filtration converges without
an infinite-filtration or completion ambiguity. Its terminal page describes
the associated graded of localized cohomology. This is the Taylor filtration,
not the `hbar`-adic filtration of an already localized module.

There is also a direct primitive argument, which excludes torsion without
relying on a spectral-sequence shorthand. Suppose the completed parent were
the full differential of a Laurent primitive. Restrict to its registered
homogeneous grading; equivariance permits the same exact highest-weight
channel used in the source certificates. Its coefficient at `hbar^r` has
native weight and length

```text
(7-r,2-r,2-r;1+r,1+r), length 10-r.
```

For `r<=-2`, a dotted degree is negative, so such primitive coefficients are
absent. The only possible negative coefficient is `X_{-1}`, in
`(8,3,3;0,0)` at length 11. The coefficient equation at `hbar^{-1}` is

```text
Q0 X_{-1} = 0.
```

The complete vanishing `H11(C/I)=0` supplies a classical finite-colour
primitive for `X_{-1}`. Subtract from the hypothetical Laurent primitive
the full differential of `hbar^{-1}` times this classical primitive. The
full square-zero identity leaves its differential unchanged, removes the
negative coefficient, and introduces no more negative powers. Its remaining
primitive is regular. The coefficient equation at order zero would now be

```text
Q0 X0 = O0,
```

contradicting the parent's independently certified classical non-exactness.
There is therefore no Laurent primitive.

In particular, the completed parent is nonzero over
\(\mathbb C[[\hbar]]\) and remains nonzero over
\(\mathbb C((\hbar))\). If any positive power of `hbar` annihilated its
regular cohomology class, dividing the resulting primitive by that power
would produce a Laurent primitive, which has just been excluded. Thus this
parent class has no `hbar` torsion. This does not assert that every class in
the full quantum cohomology is torsion-free.

## 5. Scope retained

The classical source calculation is an exact finite-colour result. The
quantum conclusion uses the same full perturbative differential, square-zero
identities, equivariance and pagewise Cartan-image theorem recorded in the
[existing theorem audit](../../quantum_ring_strict_audit_20261204/THEOREM_AUDIT.md)
and outgoing certificates. It does not reconstruct all quantum graph kernels.

The result proves nonzero formal and Laurent survival of the specified parent
class. It does not establish independence modulo the full quantum product
algebra, an untwisted physical energy, or nonperturbative protection. The
parent was already known, so this continuation is not a new bounded discovery
trial. Existing earned gates are not counted a second time; **score credit
for this completion is zero**.

All earlier boundary manifests and numerical receipts remain unchanged.
