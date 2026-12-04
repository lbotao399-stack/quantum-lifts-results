# Quantum monotone/fortuitous classification: SO/Sp coverage audit

> **Strict follow-up, 2026-12-04:** [direct product and theorem audit](../quantum_ring_strict_audit_20261204/README.md), with a [refined proposal](../quantum_ring_strict_audit_20261204/QUANTUM_FORTUITY_PROPOSAL.md). The follow-up computes the actual marked first correction and an explicit highest-weight boundary, reruns the essential rational native certificates, and separates unique membership from a choice of complement. Its proof uses an explicit highest-weight step; raw ordered corrections are not automatically highest-weight. The coverage limits and zero score credit below remain in force.

Date: 2026-12-04 (Asia/Shanghai).

Audited public main snapshot:
`c29c78dfa0dcb580f7572b0162c7ca2e2578fb83`.
Pre-publication incremental check:
`b9590b6a79b47e9daff278690afb510bd0b6a8bb` adds an Sp4 j32 discovery
registration and dimension-only feasibility receipts, with no generated
target cohomology or quantum-product decision. It adds no completed duality
comparison to the census below.
This directory makes a conditional inference from the archived census, supplies
a precise membership test, and records the remaining coverage gaps. It does
**not** claim that all currently known orthogonal/symplectic data have a complete
operator-level S-duality match. It earns no score or prospective-prediction credit.

## 1. Fixed definition and its domain

Use the actual protected quantum product of the fixed quantum theory and all
protected half-BPS multiplets with their relevant Q-closed descendants. At a
fixed finite physical-charge block, the **quantum monotone subspace** is their
product-generated image in quantum cohomology over Q((hbar)). This scalar field
allows finitely many negative powers of hbar. A class annihilated by a power of
hbar is zero in this generic formal cohomology and is not a surviving state to
classify.

Q((hbar)) uses the archived rational native coefficient conventions. If an
input retains other physical constants or parameters, retain them in the base
coefficient field as well; no operator normalization is changed by this choice.

The **quantum fortuitous quotient** is the vector-space quotient of the full
quantum cohomology by this image. It is not in general a quotient ring: the
product-generated subalgebra contains the identity and need not be an ideal.

For each nonzero quantum class there is a unique answer to:

- Does it belong to the quantum monotone subspace?
- Does its coset in the fortuitous quotient vanish?

If “fortuitous class” means “class with a nonzero coset”, this gives a unique
binary membership label, including mixed classes. It does not give a canonical
pure fortuitous representative or a decomposition into two complementary
subspaces. A physical positive two-point inner product would give an orthogonal
complement, but that additional input is not reconstructed by the census.

The definition fixes the full protected-generator subspace, not an arbitrarily
chosen single-trace basis or arbitrary higher-order completions. Coherent
changes of scheme must transport Q, the protected generators and the product
together; these preserve membership. Choosing a different product without
transporting the rest is a different problem.

This is a product-based quantum definition. Its identification with the image
of an entire quantum rank covering needs a separate compatibility theorem.
Classical monotones in the present N=4 trace construction are represented by
products of the protected single-trace classes: Chang–Lin,
[arXiv:2510.24008, section 2, equations (2.7)–(2.10)](https://arxiv.org/pdf/2510.24008).
We use this identification explicitly in the deductions below. A quantum
covering for arbitrary sectors is not constructed here.

## 2. Exact finite-dimensional decision rule

At a fixed finite physical-charge block, retain the complete incoming and
outgoing Q-matrices and all allowed protected quantum products. Work over
Q((hbar)), or over Q(hbar) when all matrix entries are rational functions; their
ranks agree because extension to the Laurent-series field is a field extension.

The membership criterion is

```
rank [incoming Q | all quantum products | candidate]
  = rank [incoming Q | all quantum products].
```

The candidate must first be Q-closed. If its column belongs to incoming Q alone,
it represents zero and is reported separately.

The dimensions are

```
quantum cohomology dimension
  = chain-block dimension - rank(outgoing Q) - rank(incoming Q)

quantum monotone dimension
  = rank[incoming Q | all quantum products] - rank(incoming Q)

quantum fortuitous dimension
  = chain-block dimension - rank(outgoing Q)
    - rank[incoming Q | all quantum products].
```

These formulas include finite-colour identities, boundaries, hbar-divisible
products and operator mixing. All ranks must use the same complete native
coordinate frame and the full physical-charge orbit, rather than a single
classical Taylor/letter slice.

For a **partial** product list, the second expression is only a lower bound and
the third only an upper bound. Nonmembership in a partial span is
**undetermined**, not a proof of fortuity. Finite loop truncation proves an
all-order answer only if the grading rules exclude every omitted order.

`quantum_classifier.py` implements this linear-algebra rule on supplied exact
matrices. It checks nilpotence at the displayed block, product closure and
candidate closure. It does not enumerate the physical complex or certify the
caller's assertions of input completeness. Its tests are mathematical controls,
not native SO/Sp calculations.

## 3. Exhaustion theorem used for the low-level comparison

Fix a complete finite level, including every possible incoming and outgoing
charge sector, and assume every classical monotone is represented by a product
with a closed all-order quantum completion. Write h and f with their existing
census meanings: h is the full classical cohomology dimension and f the
classical fortuitous quotient dimension.

Then d1 vanishes on the classical monotone subspace, which has dimension h-f.
If rank(d1)=f, then

```
dim ker(d1) = h-rank(d1) = h-f
           = dim(classical monotone subspace).
```

Containment and equality of dimensions imply that ker(d1) is exactly the
classical monotone subspace. Hence every E2 class is represented by a protected
product with an all-order closed lift. Every later differential is zero on the
whole E2 page. Thus E2=E_infinity and the localized quantum product image exhausts
quantum cohomology: the quantum fortuitous quotient is zero.

The same argument applies immediately if f=0. More generally, quantum fortuity
is bounded above by f-rank(d1), under the same completion hypothesis; equality
need not hold because hidden hbar-divisible products can shrink the quotient.

This theorem is a deduction, independent of S-duality. Applying it to old
modular census ranks does not turn those ranks into newly certified rational
ranks. The historical [p] and other qualifications remain in force.

## 4. Complete low-level nonisomorphic pairs

The counts below are **highest-weight multiplicities**, not numbers of all
states after multiplying by flavour and spin representation dimensions.

| Pair | j | full classical h, SO | full classical h, Sp | classical f, SO | rank d1, SO | quantum dimension, each | inferred quantum f, SO/Sp |
|---|---:|---:|---:|---:|---:|---:|---|
| SO7/Sp3 | 18 | 497 | 495 | 1 | 1 | 495 | 0/0 |
| SO7/Sp3 | 19 | 649 | 647 | 1 | 1 | 647 | 0/0 |
| SO7/Sp3 | 20 | 1236 | 1230 | 3 | 3 | 1230 | 0/0 |
| SO7/Sp3 | 21 | 1646 | 1636 | 5 | 5 | 1636 | 0/0 |
| SO7/Sp3 | 22 | 3047 | 3029 | 9 | 9 | 3029 | 0/0 |
| SO9/Sp4 | 20 | 1304 | 1304 | 0 | 0 | 1304 | 0/0 |
| SO9/Sp4 | 21 | 1736 | 1736 | 0 | 0 | 1736 | 0/0 |
| SO9/Sp4 | 22 | 3279 | 3277 | 1 | 1 | 3277 | 0/0 |

Sp has classical f=0 in every displayed row. At earlier levels the complete
classical census likewise has f=0 on both sides. Accordingly the whole compared
window through j=22 has zero quantum fortuitous quotient, subject to the
archived census and product-theorem inputs.

For each complete level,

```
rank d1 = (full classical h - dim E2)/2.
```

For example, the SO7 ranks are

```
(497-495)/2 = 1
(649-647)/2 = 1
(1236-1230)/2 = 3
(1646-1636)/2 = 5
(3047-3029)/2 = 9.
```

This must not be confused with the number of sectors on which d1 is nonzero:
at j=21 there are four such sectors of total rank five, and at j=22 seven of
total rank nine.

The machine comparison records 29 classical physical-charge mismatches and
zero E2 mismatches for SO7/Sp3. These are chargewise comparison **receipts**;
the raw per-charge matrices are not reconstructed here. The quantum monotone
dimension equals the full quantum dimension in the stated window, so the
fortuitous zero-count comparison follows charge by charge as well. This is not
an explicit product-preserving operator dictionary.

Sources:
[SO7/Sp3 comparison](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c29c78dfa0dcb580f7572b0162c7ca2e2578fb83/data/sdual_SO7_Sp3.txt),
[SO9/Sp4 comparison through j19](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c29c78dfa0dcb580f7572b0162c7ca2e2578fb83/data/sdual_SO9_Sp4.txt),
[supplement section S3, including SO9/Sp4 j20–22](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c29c78dfa0dcb580f7572b0162c7ca2e2578fb83/supplement/supplement.tex).

## 5. The exceptional j24 relation and a whole-level Sp3 consequence

The established relation in its unchanged normalization is

```
Q0 K = P0,
[P1-Q1 K] = -112[omega_low],
Fhat = -(P-QK)/(112 hbar),
[P] = -112 hbar[Fhat].
```

Fhat is regular at Sp3 and survives all incoming differentials. Therefore the
exceptional class belongs to the localized protected-product image.

At its physical charge, the archived SO and Sp survivor dimensions are both
150; the Sp classical split is 149 monotones plus one fortuitous class, while
the SO survivors have monotone leading representatives. The product relation
makes the quantum fortuitous count zero on each side in that charge block,
conditional on the archived finite-colour ranks.

There is a stronger consequence for the **entire Sp3 j24 level**. The complete
81/81-sector census gives

```
h = 7408,  f = 1,
classical monotones = 7408-1 = 7407.
```

Its unique fortuitous sector is (5,2,2;1,1)_9, precisely omega_low's sector.
The 7407 monotones have closed product completions, and Fhat completes the
remaining class. Thus every E1 class lifts, all differentials vanish on this
complete level, and

```
quantum cohomology dimension = 7408,
localized quantum monotone dimension = 7408,
quantum fortuitous dimension = 0.
```

This is a conditional consequence of the complete census and exact special
relation, not a freshly evaluated 7408-column quantum product matrix.

It does **not** determine the full SO7 j24 answer: the old whole-level SO7
census contains 10/81 sectors, and the newer 150-class physical block does not
complete the remaining level.

Sources:
[complete level census](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c29c78dfa0dcb580f7572b0162c7ca2e2578fb83/data/N4_SO_Sp_levels.csv),
[exact product relation](https://github.com/lbotao399-stack/quantum-lifts-results/blob/9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9/algorithms/dual_singlets_20261118/taylor_hooks/bmn_633/README.md),
[scope of independent j24 audit](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c29c78dfa0dcb580f7572b0162c7ca2e2578fb83/algorithms/so_sp_j24_independent_audit_20261204/README.md).

## 6. A surviving zero-jet fortuitous class cannot be absorbed

This is a selection-rule check that the proposed definition does not erase all
fortuity. It is an analytic deduction using existing SU2/SO3/Sp1 data, not a new
scan of those groups.

Q_r raises each spacetime Taylor degree by r. The r-th N=4 product correction
has r cubic vertices and 2r physical edges. Consequently its total
odd-coordinate degree changes by 3r-6r=-3r and its letter count by
3r-4r=-r. Preservation of E and J_R then gives

```
0 = delta E   = -2r + delta n_plus + delta n_minus,
0 = 2 delta J_R = delta n_plus - delta n_minus,
delta n_plus = delta n_minus = r.
```

Thus coefficientwise projection onto zero spacetime Taylor degrees sends the
full quantum differential to Q0 and the quantum product to the ordinary
product. The selected protected generators project into the ordinary graviton
generator space. Allowing hbar^{-1} does not change a coefficient's Taylor
degrees.

Suppose a surviving quantum class with classical zero-jet leading term
O_0 belonged to the localized product image. Clearing the finite Laurent poles
would give a power of hbar times that class equal to a quantum product
combination plus a Q-boundary. Project to zero jets and compare the coefficient
at that same power of hbar. This writes O_0 as an ordinary graviton product
combination plus a Q0-boundary, contradicting its classical fortuity.
The same projection excludes hbar-torsion of a closed lift.

The existing SO3/Sp1 threshold class has native charges (4,4,4;0,0)_7,
j=24, a proved closed quantum completion, and complete classical f=1.
The projection supplies the quantum lower bound one; classical product
completions supply the upper bound one. Therefore

```
quantum fortuitous count at SO3/Sp1 j24 = 1/1.
```

Through j23 both sides have zero classical f and hence zero quantum f.
For SO5/Sp2 the first fortuitous class has (n_plus,n_minus)=(1,1),
so first-order product-relation absorption is allowed. Its existence or absence
needs the actual product relation; the classical f sequence 1,2,6,9 at
j20,21,22,23 cannot simply be relabelled as quantum f.

The Lie algebra isomorphisms at ranks one and two intertwine the corresponding
local formal differential and the intrinsic protected product when their
couplings are identified. They ensure equality between these two descriptions;
they do not determine an otherwise uncomputed common quantum quotient dimension.

Sources:
[supplement S3 and threshold completion in S8](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c29c78dfa0dcb580f7572b0162c7ca2e2578fb83/supplement/supplement.tex),
[all-order product grading, the formula labelled eq-2-63 in the source](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex).

## 7. What is and is not matched

| Pair/scope | Quantum fortuity conclusion | Remaining issue |
|---|---|---|
| SO3/Sp1 through j23 | 0/0 | Existing-census and product-theorem inputs |
| SO3/Sp1 j24 | 1/1 by zero-jet obstruction and known survival | No new native replay |
| SO5/Sp2 through j19 | 0/0 | Existing-census inputs |
| SO5/Sp2 j20–23 | Equal under the Lie-algebra/product identification; each level bounded by classical f=1,2,6,9 | Actual common saturated product rank not computed here |
| SO7/Sp3 through j22 | 0/0; full surviving multiplicities match chargewise in archived receipt | Generic formal conclusion, not exact physical S-duality |
| SO7/Sp3 j23 | Sp3 quantum f=0; SO7 classical f=11 | No complete saved j23 d1/product comparison in the audited sources |
| SO7/Sp3 exceptional j24 physical block | 0/0, 150 surviving highest-weight classes each | Limited physical block |
| Sp3 full j24 | Quantum dimension 7408, quantum f=0, conditional deduction | Full SO7 counterpart incomplete |
| SO9/Sp4 through j22 | 0/0; chargewise survivor counts match | j20–22 extension is in supplement, absent from raw txt |
| SO9/Sp4 j23 | Sp4 quantum f=0; SO9 classical f=2 | Complete quantum comparison not present |
| SO11/Sp5 through j24 | 0/0 since the complete classical f is zero on both sides | Full SO11 total is not h_computed; no saved complete per-charge dual table found |
| SO11/Sp5 j26 | Specific SO11 first pairing is known | Whole level partial: 48/94 versus 32/94 sectors |
| SO11 j36, SO13 j42 and j48 | Specified d3 pairings remove their named sources/targets | No complete dual Sp5/Sp6 cohomology and product quotient at those levels |
| Sp3 omega at j28 and SO7 BMN j28 | Exact classical quotient and restricted BMN results exist | No full-jet paired quantum-product census inferred from these |
| Sp4 j32 prospective search | Dimension-only feasibility, no quantum fortuity count | Target cohomology and quantum-product image are not yet supplied |

SO(2N) data, including SO12 and SO14, are not SO(2N+1)/Sp(N) pairs.
Their Langlands-dual Lie algebra is of the same D type. They must not be added
to an orthogonal/symplectic matching table by dimension alone.

The known higher-order equations are specific-source certificates. For example,

```
SO11 j36: -17280+25920 = 8640,
          d3[O0] = 8640[S^6] != 0.
```

This does not give the dimension of the entire j36 quantum cohomology or its
fortuitous quotient. Other archived source normalizations must not be replaced
by this coefficient.

Likewise an E5 or E6 survivor is not automatically a permanent quantum class,
and a formal closed continuation still needs an incoming/torsion exclusion.

Sources:
[orthogonal first-obstruction proof and exact chain scope](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c29c78dfa0dcb580f7572b0162c7ca2e2578fb83/algorithms/orthogonal_extremal_first_20261203/README.md),
[discussion and historical higher-rank links](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c29c78dfa0dcb580f7572b0162c7ca2e2578fb83/RESEARCH_DISCUSSION.md),
[Sp3 exact classical quotient](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c29c78dfa0dcb580f7572b0162c7ca2e2578fb83/algorithms/fortuitous_duals_20261123/positive_sector/README.md).
The later dimension-only registration is
[Sp4 j32 REGISTER.json](https://github.com/lbotao399-stack/quantum-lifts-results/blob/b9590b6a79b47e9daff278690afb510bd0b6a8bb/algorithms/sp4_discovery_20261204/REGISTER.json).

## 8. Reproduction and interpretation

- `python3 numeric/audit_numeric.py`: verify frozen input Git blob hashes and
  parse all 258 census rows, 10 groups and 5 rank pairs.
- `python3 test_quantum_classifier.py`: exact algebraic controls for the
  classifier, including hidden hbar-divisible products, disappearing torsion,
  boundary changes and incomplete generator lists.
- `python3 derive_coverage.py`: reproduce the conditional exhaustion arithmetic
  and the separate Sp3 j24 consequence, with their assumptions retained in JSON.

A deliberately small algebraic control shows why classical data alone do not
give quantum fortuity: the two product matrices diag(1,hbar) and diag(1,0)
have identical images at hbar=0 but have ranks two and one over Q((hbar)).
No higher-rank physical theorem is inferred from that control.

The exact membership question is well-defined for every nonzero quantum class
once the complex, protected-generator space, actual quantum product and
coefficient field are fixed. A finite N=4 charge block with complete bounded
polynomial maps makes it a terminating exact linear-algebra calculation.
Missing maps are a data limitation, not a license to declare nonmembership.

For an exact nonperturbative statement one needs the exact physical
cohomology/product. Formal localization supplies no instanton calculation or
continuation between dual weak-coupling cusps. An exact product-compatible
S-duality would preserve the monotone subspace and its vector-space quotient;
that implication is conditional and is not used as evidence in this audit.

