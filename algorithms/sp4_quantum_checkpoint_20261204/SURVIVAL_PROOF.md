# Sp(4) parent: complete formal perturbative survival

**Complete native incoming vanishing and formal perturbative survival.**
Both decisive minors and all195 augmented rows have passed independent
reconstruction. The complete311-vector rational identity basis is exported.
The formal outgoing implication retains the manuscript hypotheses stated
in Section4; it is not promoted to a physical or nonperturbative theorem.

## Existing conventions and inherited classical class

Use the repository's flavour-first weight `lambda`, native length `Y`,
classical differential `Q0`, full perturbative coefficients `Q1,Q2`, and
correction coefficients `O0,O1,O2`. No letter, trace, quantum coefficient
or operator normalization changes. In the incoming proof, `C` denotes the
already constructed universal trace complex and `I` its full Sp(4)
finite-colour identity subcomplex; the native finite complex is `C/I`.
These are the complexes used in the preceding incoming reviews.

The inherited classical certificate supplies a nonzero primitive fortuitous
parent in `Sp(4)=USp(8)` at

```text
lambda = (7,2,2;1,1),  Y = 11,
E = 13,  J_L = 1,  J_R = 0,  R = (7,2,2),  j = 28.
```

Its published representative has 47330 native trace terms. The exact odd
return has coefficient 72 and the complete parent separator annihilates
every classical boundary, stable specialization, proper product and
admissible descendant. This inherited result is pinned by
`../sp4_discovery_20261204/PRIMITIVE_CERTIFICATE.json` and its independent
review. It is not recounted as a new discovery here. The parent class is
highest weight; its raw printed cochain need not be literally highest.
The complete native differential is equivariant for the even flavour and
dotted-spin actions. Highest-weight projection is exact in these finite
characteristic-zero representations. Projecting the raw parent therefore
changes its representative within the same cohomology class and places
the induced obstructions in the complete highest-weight sectors certified
below. A solution for the projected representative transports back by
adding the full Q-image of the primitive of that classical-boundary
difference; its leading coefficient restores the raw representative and
its higher coefficients restore closure. No quantum chain-map property
of the classical odd transport is asserted.

## 1. Exhaustive incoming and outgoing order bounds

The native quantum charge shift gives the following complete correction
and residual sectors:

| Coefficient or residual | Flavour-first weight | Y |
|---|---|---:|
| `O0` | `(7,2,2;1,1)` | 11 |
| `O1` | `(6,1,1;2,2)` | 10 |
| `O2` | `(5,0,0;3,3)` | 9 |
| `Q1 O0` | `(6,1,1;2,2)` | 11 |
| `Q1 O1 + Q2 O0` | `(5,0,0;3,3)` | 10 |

At total perturbative order `r>=3`, the second and third flavour counts
are `2-r<0`. Thus every higher correction or residual space is absent.
This statement concerns every homogeneous correction, not a chosen ansatz.

A positive incoming page `r` would require the complete source

```text
lambda_source = (7+r,2+r,2+r;1-r,1-r),
Y_source = 10+r.
```

For `r>=2`, both dotted counts are negative. Only `r=1` is possible, and
its complete source is `(8,3,3;0,0)` at length 11. The unchanged native
charge derivation is in `../symplectic_family_20261204/charge_manifest.py`.
No classical odd transport is assumed to commute with the quantum maps.

## 2. Exact elimination of the entire incoming source

The independently checked complete dimensions are

| Y | Universal dimension | Finite Sp(4) dimension | Identity dimension |
|---:|---:|---:|---:|
| 10 | 5039 | 5023 | 16 |
| 11 | 9521 | 9389 | 132 |
| 12 | 9466 | 9155 | 311 |

The full universal maps, their nonzero minors and independent literal
nilpotence imply over the rationals

```text
rank(Q0 : C10 -> C11) = 3767,
rank(Q0 : C11 -> C12) = 5754,
dim H11(C) = 9521 - 3767 - 5754 = 0.
```

The new boundary certificate extends the inherited independently
reconstructed order-115 minor to order 116. Its determinant is 877617
modulo 1000003. The added native source has 9159 exact terms and its full
image has 28582 exact terms; the separate literal reconstruction, all 384
image functionals and exact nilpotence agree. Thus
`rank(Q0 : I11 -> I12)>=116`. The separately verified complete length-ten
identity map has rank 16; nilpotence and `dim I11=132` also give the upper
bound `132-16=116`. No full 132-vector source basis is assumed.

The augmented certificate independently
reconstructs all 195 selected rational Pfaffian identities, their full
native Q0 images, all 384 fixed integer functionals on each image, and
all sixteen Cartan values on the same source row. Its nonzero order-195
minor, of determinant 919103 modulo 1000003, then proves the combined
rational rank is at least 195. The original construction goal was 196;
that goal was not reached and remains recorded as such. The independent
boundary improvement changes the sufficient mathematical criterion.
It also proves why further search for196 would be futile in this family:
every such combined map kills the certified116-dimensional boundary
subspace of the311-dimensional source, so its rational rank is at most
`311-116=195`, regardless of how many additional Cartan evaluation points
or image functionals are appended. The completed195 certificate reaches
this exact upper bound. The observed image-feature rank184 remains only
a lower bound on the full native Q0 rank; it is not assigned as that
map's exact rank.

The combined map kills `Q0(I11)`: complete Q0 images vanish by exact
nilpotence, and Cartan restriction kills every universal classical
boundary. Therefore

```text
116 <= dim Q0(I11)
    <= dim ker(combined map on I12)
    <= 311 - 195
     = 116.
```

Every inequality is an equality. In particular, the complete rational
kernel is exactly `Q0(I11)`. No sampled Cartan injectivity or injectivity
of the hash compression is assumed. The compressed map is used only
for a certified lower rank. Its integer feature weights and Cartan
assignments lift to exact rational linear functionals, and the frozen
projector denominators are invertible at the certified prime.

The 116 boundary images together with the 195 selected identity sources
form a complete rational basis of `I12`. Applying the combined map to a
linear relation kills the boundary part and forces every coefficient
of the last 195 vectors to vanish. The independent boundary minor then
forces the other 116 coefficients to vanish. Their number is exactly
`116+195=311`; the exported recipes retain the original rational highest
projector and differential, without changing any normalization.

Every identity which is a boundary in `C12` lies in this combined
kernel, so it is already a boundary in `I12`. Thus
`H12(I) -> H12(C)` is injective. The exact sequence

```text
H11(C) -> H11(C/I) -> H12(I) -> H12(C)
```

and `H11(C)=0` give `H11(C/I)=0`. Equivalently, the complete finite ranks
are calculated without replacing universal dimensions by finite ones:

```text
dim ker(Q0|I11) = 132 - 116 = 16,
rank finite incoming = 3767 - 16 = 3751,
rank finite outgoing = 5754 - 116 = 5638,
dim complete finite source cohomology = 9389 - 3751 - 5638 = 0.
```

The universal acyclicity puts every vector of `ker(Q0|I11)` in the
universal incoming image, which justifies the first rank subtraction.
The combined-kernel equality gives
`Q0(C11) intersect I12 = Q0(I11)`, which justifies the second.
Nonzero Cartan-detected identity cohomology at length 12 is permitted;
claiming that the entire identity complex is acyclic is unnecessary.

The only possible positive incoming differential consequently has zero
classical source cohomology. All higher incoming orders are absent by
the charge bound. This excludes incoming quantum boundaries throughout
the finite perturbative filtration, including potential hbar-torsion of
the completed class.

## 3. Complete outgoing obstruction calculation

The independently certified first residual target is acyclic:

```text
13035 - 10491 - 2544 = 0.
```

The exact differential identity and classical closure give

```text
Q0 Q1 O0 = -Q1 Q0 O0 = 0,
Q0 O1 = -Q1 O0.
```

Every solution and every homogeneous Q0-closed addition to `O1` is
admitted. The second residual obeys the full nilpotence relation:

```text
Q0(Q1 O1 + Q2 O0)
  = -Q1 Q0 O1 + Q0 Q2 O0
  = Q1 Q1 O0 - Q1 Q1 O0 - Q2 Q0 O0
  = 0.
```

The complete second target has

```text
1451 - 1198 - 227 = 26
```

classical classes. The independent combined order-253 minor proves that
Cartan restriction is injective on all 26. Under the manuscript's
already adopted pagewise Cartan-image theorem, every incoming induced
perturbative image is in the Cartan kernel. First-page images therefore
vanish in this target. Its second page remains a subspace of the same
Cartan-injective classical cohomology, so the second induced image also
vanishes. It follows that

```text
Q0 O2 = -Q1 O1 - Q2 O0.
```

Changing `O1` by any classical cycle changes the residual by a first
image, which is zero in this entire target cohomology. No freedom is
frozen to obtain the result. The last correction space itself has zero
classical cohomology by the separately inherited rank-persistence result;
this does not replace the Cartan-injectivity calculation on its target.

All terms of total perturbative order at least three have negative
flavour counts. Hence the closure is the exact finite identity

```text
Q(O0 + hbar O1 + hbar^2 O2) = 0.
```

The earlier outgoing packet supplies an existence certificate for the
corrections. Explicit complete coefficient arrays for `O1,O2` are not
produced by the present proof.

## 4. Precisely stated conclusion and assumptions

With both independent rank checks passed, the previously established classical
primitive fortuitous Sp(4) parent has an all-order closed formal completion
and survives every possible incoming perturbative page. The exact finite
charge bounds ensure that this is a terminal-page decision, not survival
through a chosen truncation. In the stated formal complex it also remains
nonzero after extending from formal power series to Laurent series.

The filtration used for this terminal-page comparison is the bounded
native Taylor-count filtration at the fixed total charges. It is not the
hbar-adic filtration after hbar has been inverted. To see nonexactness
after localization directly, a hypothetical Laurent primitive has only
finitely many negative powers. Multiplication by a sufficiently large
power of hbar would give a formal primitive for `hbar^k` times the completed
parent. Its leading nontrivial classical coefficient would make the parent
a classical boundary or supply an incoming differential on a positive
page. The inherited classical certificate excludes the former; the full
zero first source and the negative dotted degrees at every higher incoming
order exclude the latter. Bounded native filtration makes these the
exhaustive possibilities. Thus no such formal multiple is exact, and no
Laurent primitive exists.

The outgoing implication retains the adopted pagewise Cartan-image theorem
and full-kernel/formal-comparison hypotheses of manuscript commit
`dce551d92bb68944579064e256fbc07a797deca6`, explicitly audited in
`../quantum_ring_strict_audit_20261204/THEOREM_AUDIT.md`. This packet does
not reconstruct all physical graph kernels or an untwisted operator map.
The incoming classical vanishing theorem itself does not need that
quantum Cartan-image hypothesis.

Classical proper-product independence does not prove quantum-product
independence. A cancellation between leading classical product relations
can leave a higher-hbar multiple of a primitive class. This proof neither
excludes that possibility nor calls the completed parent a new independent
quantum-ring generator. It also makes no instanton, nonperturbative,
physical energy, or new Pro-budget discovery claim.

The target was already disclosed and its classical primitive gate was
already credited. Completing its lift status is new mathematical progress
but does not by itself close a further unchanged score gate. The single
research score must remain unchanged unless another complete test passes.
