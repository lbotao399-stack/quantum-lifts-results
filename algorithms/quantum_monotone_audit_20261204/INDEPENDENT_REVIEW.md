# Independent scientific review of the SO/Sp quantum classification audit

Date: 2026-12-04 (Asia/Shanghai).

Reviewer: independent delegated analysis, without modifying the report.

Reviewed file: `README.md`.

Reviewed SHA256:
`2330e57b11f0454c86a7c97955b2808ea37fca32455464bbd63236561e76d34a`.

## Verdict and review scope

**No blocking mathematical error was found in the reviewed version.** The
exhaustion statements are valid conditional deductions from the stated census
and protected-product hypotheses. They are not independent reconstruction of
the historical finite-colour matrices. The report keeps this distinction, the
incomplete higher-rank coverage, and the formal/nonperturbative distinction.

I independently inspected the current census tables, supplement, discussion,
and orthogonal/fortuity documentation at public results commit
`c29c78dfa0dcb580f7572b0162c7ca2e2578fb83`. For the zero-jet argument I also
independently retrieved the complete manuscript source at
`dcab65c7d758aef018b61e0b71ce398dca20c4d4` and read the marked product graph
formula, its vertex/edge counts, and the charge-grading appendix. I checked
the existing SU2 threshold completion in the supplement. This review did not
perform a new SU2, SO, or Sp sector scan, nor a new native matrix replay.

## 1. Definition, uniqueness, and finite-dimensional membership

The proposed definition gives an unambiguous membership question after fixing
the quantum complex, actual protected product, protected-generator subspace,
and coefficient field. A nonzero class either belongs to the specified image
or has a nonzero coset. A class with both monotone and complementary components
therefore has a nonzero coset; this is a binary membership classification, not
a canonical decomposition into two sorts of pure representatives.

The report correctly calls the fortuitous object a vector-space quotient.
A subalgebra containing the identity is generally not an ideal, so the same
quotient must not be assigned an induced ring multiplication.

Removing hbar-torsion by localization is essential. An hbar-torsion class is
zero over the Laurent-series field and cannot be counted as a surviving
quantum state. The report implements that distinction explicitly.

The displayed rank formulas are valid for a complete coordinate frame,
complete incoming and outgoing maps, and closed product columns. A partial
product list yields only a lower bound on the monotone image and an upper
bound on the fortuitous quotient. The report correctly withholds a fortuity
claim from mere nonmembership in a partial span.

The use of Q((hbar)) presumes the existing rational native conventions. If
one retains additional physical parameters or nonrational constants in the
matrix coefficients, the base coefficient field must contain those existing
coefficients; this is a scalar extension, not a new normalization. None of
the mathematical membership arguments requires rescaling the physical
operators.

## 2. Low-level exhaustion theorem

For the complete fixed-j complex, Q preserves j. Consequently an omitted
larger-j sector cannot supply an incoming differential. Completeness of the
fixed-j complex, including all auxiliary Taylor/letter slices, is the relevant
hypothesis; a single physical-charge target block alone would not suffice.

Given the identification of classical monotones with protected graviton
products and their all-order closed completions, the classical monotone space
is contained in the kernel of d1. Its dimension is h-f. If rank(d1)=f, then

```
dim ker(d1) = h-rank(d1) = h-f.
```

The containment is therefore equality. Every E2 class has a closed protected
product representative. Since this covers every potential source on E2,
all later differentials vanish, including potential incoming differentials.
The localized product image exhausts the generic formal cohomology.

The stated more general upper bound also follows without assuming that the
entire first image lies in the monotone subspace:

```
dim E2 = h-2 rank(d1),

dim(image of classical monotones in E2)
  = h-f-dim(im(d1) intersect classical monotones),

dim(E2 / image of classical monotones)
  = f-2 rank(d1)+dim(im(d1) intersect classical monotones)
  <= f-rank(d1).
```

Closed product representatives and further incoming differentials cannot
increase the eventual quotient beyond this upper bound. Hidden hbar-divisible
products can decrease it, as the exceptional j24 relation demonstrates.

The numerical applications at SO7 j18--22 and SO9 j22 satisfy the required
rank equality in the archived tables. The report correctly distinguishes
total differential rank from the number of sectors carrying nonzero maps.

**Condition retained:** this argument does not promote modular historical
rank assertions to independently certified rational ranks. Their original
certification qualifications must remain attached to every numerical result.

## 3. Entire Sp3 j24 level

The archived census has 81/81 sectors completed, h=7408, and f=1. Its unique
fortuitous sector is (5,2,2;1,1)_9. Under the established identification of that
class with omega_low and the certified regular completion Fhat, the report's
whole-level deduction is valid:

```
7408-1 = 7407 classical monotones with closed product completions,
1 further class completed by Fhat,
[P] = -112 hbar [Fhat].
```

Every E1 class therefore has a closed completion. For this complete finite
level, all higher differentials vanish. After localization, Fhat belongs to
the product image, so both the generic cohomology dimension and the saturated
product dimension are 7408, and the fortuitous quotient is zero.

This conclusion depends on the complete census, identification of its unique
fortuitous direction, the protected-product theorem, and the regular Fhat
construction. It is not a newly evaluated 7408-column quantum matrix.

The report correctly does not transfer the result to the entire SO7 j24
level: its old whole-level record has only 10/81 sectors. The newer 150-class
physical-charge block cannot fill that coverage gap by itself.

## 4. SO11/Sp5 through j24

The complete classical fortuitous count is zero on both sides through this
level. The f=0 case of the exhaustion argument therefore proves zero generic
quantum fortuitous quotient, conditional on the census and product theorem,
without needing the full numerical cohomology dimension.

The report correctly does not identify the SO11 `h_computed` value with its
full cohomology total. At j24, 62 of its 81 sectors are treated in the stable
range and excluded from that column. The value 651 cannot be compared directly
with Sp5's complete value 8374. Zero fortuitous quotients on both sides do not
by themselves establish equality of the complete cohomology dimensions or an
operator-level duality dictionary.

## 5. Independent check of the zero-jet projection argument

The pinned manuscript source explicitly states that an order-r product graph
has r cubic vertices and 2r physical contractions. Its marked auxiliary edge
is excluded from the physical contractions. Each cubic N4 interaction has
total odd-coordinate degree three, and each physical contraction removes
component degrees summing to three. Therefore

```
delta Theta = 3r-3(2r) = -3r,
delta Y     = 3r-2(2r) = -r.
```

The regular product preserves the additive physical charges. Using the
unchanged source charge dictionary gives

```
0 = delta E
  = ((-3r)+(-r))/2 + delta n_plus + delta n_minus
  = -2r + delta n_plus + delta n_minus,

0 = 2 delta J_R = delta n_plus-delta n_minus,

delta n_plus = delta n_minus = r.
```

The same degree losses add for iterated products. All Taylor degrees are
nonnegative. Thus every positive-order product correction has positive Taylor
degree in both directions and disappears under projection onto zero jets.
The tree product restricts to the ordinary product. Q0 preserves the Taylor
degrees, whereas Qr with r>0 raises each by r; projection therefore intertwines
the full quantum differential with Q0. Homogeneous finite-colour identities
respect this projection.

The selected protected generators can be represented by the existing
single-graviton components, which are closed under every Qr. Their zero-jet
projections lie in the ordinary graviton space. This generator-projection
condition is necessary: arbitrarily adding fortuitous quantum completions to
the designated generators would change the proposed definition. The report
expressly fixes the protected-generator subspace and excludes that freedom.

Now assume a regular closed lift of a classically fortuitous zero-jet O_0
belongs to the localized product image. Clear the finitely many Laurent poles
in both product coefficients and the boundary primitive. Project to zero jets
and extract the coefficient of the same hbar power used to multiply the lift.
The result writes O_0 as an ordinary graviton-product combination plus a
Q0-boundary. This contradicts classical fortuity. Multiplication by hbar does
not change any Taylor degree, so allowing finite Laurent poles cannot evade
the argument.

The identical projection applied to a hypothetical relation in which a power
of hbar times the lift is a Q-boundary would make O_0 Q0-exact. It also excludes
hbar-torsion of the closed lift.

The supplement supplies the existing SU2 threshold completion with coefficient
degrees 12,9,6,3,0 and derivative totals 0,2,4,6,8. Its leading sector is
(4,4,4;0,0)_7 at j24. Combined with complete classical f=1 and the closed
completions of classical monotones, the zero-jet argument gives exactly one
generic quantum fortuitous quotient direction at SO3/Sp1 j24. This is an
analytic consequence of existing data, not a new scan.

**Scope:** this argument applies to the fixed perturbative complex and product.
It does not exclude an independently defined nonperturbative correction that
fails the asserted jet grading. It also does not decide SO5/Sp2's first
fortuitous sector, whose Taylor degrees are (1,1); the report correctly leaves
that absorption question open.

Primary grading source:
[marked product formula and Appendix A](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex),
equations with source labels `eq-2-31`, `eq-2-63`, `eq-E-charges`, and
`eq-E-grading`.

## 6. Coverage and physical interpretation

The report correctly records all of the following limitations:

- The raw SO9/Sp4 comparison text ends at j19; the j20--22 extension is in the
  supplement rather than that raw file.
- The SO7/Sp3 and SO9/Sp4 j23 comparisons are not completed by the supplied
  earlier d1 tables.
- Specific SO11 and SO13 d3 certificates do not compute entire high-level
  cohomology or its product quotient.
- SO(2N) data are not B/C dual pairs; their dual Lie algebra is of D type.
- Finite-page survival, a formally closed cochain, and a nonzero permanent
  localized class are distinct assertions.
- No exact nonperturbative product, instanton calculation, or continuation
  between dual weak-coupling cusps is constructed by Laurent localization.

No additional score, new native discovery, or complete high-rank duality claim
is justified by this review. The accepted outcome is a precise conditional
classification, several valid exhaustion deductions, a valid zero-jet
nonabsorption result, and an explicit inventory of the remaining data gaps.

## 7. Final pre-publication update

The final report incorporates the coefficient-field qualification above and
adds the prospective Sp4 j32 registration. I independently retrieved
`algorithms/sp4_discovery_20261204/REGISTER.json` and the commit record at
`b9590b6a79b47e9daff278690afb510bd0b6a8bb`. The commit directly follows the
audited baseline and adds that registration and two dimension-feasibility
receipts.

The registration explicitly states that the target formal basis, Q matrices,
native frames, identities, and kernel/representative have not been generated.
Its finite cochain dimensions 11352, 11439, and 5516 at lengths 10, 11, and 12
are dimension data, not cohomology or quantum-product ranks. Its classical
fortuity and primitive-quotient calculations are prospective work.

The added report row correctly assigns no quantum fortuity count or completed
duality comparison to this registration. These additions do not change the
accepted mathematical conclusions or their qualifications. The reviewed hash
above refers to this final report version.
