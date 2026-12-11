# Public primitive-family inventory: preparatory review

This review reads the frozen public inventory and existing public
classification receipts. It performs no new target character calculation,
cohomology calculation, representative search, or relation-matrix search.
It does not supply a candidate. The result is an eligibility finding;
novelty credit still requires the trial's complete joint quotient.

**Planning exposure.** `SU(5)`, pure dotted weight `(7,7)` and letter
length `11` were explicitly discussed before the prospective trial was
frozen. This input was not introduced unseen after registration. No
representative, finite target character or cohomology answer for it was
computed or supplied during this review. Any later complete-window trial
must retain that planning history in its process log and must be assessed
under the unchanged novelty and budget rules.

## Frozen sources and scope

The unchanged `protocols.focused.novelty` provision in the unified
milestones fixes the project baseline at
`8f546baf1b60121e15b0806ef87f02aeee190068`, the public claim ledger at
`d6ac4814ca39420459faee1a7ed07fa4c5fe7871`, and all scientific public links
in the evidence ledger. This review uses the full evidence ledger at
`2c179ab782dbd396d787e58889e9898ae41a17bd`. Its two additions relative to
`18039d8a5d8ba91807a5bc9922ebef3dcf60e295` are the December 11 spectral
calibration and its independent review; both are explicitly classified as
`non_family`.

`registry_review.py` reconstructs only the public ledger files needed for
this audit, verifies every compressed chunk and both aggregate hashes,
and verifies each extracted file against the frozen manifest. Its
`registry-review.json` receipt records all source hashes and the complete
public metadata lists used here. The source graph has 764 immutable
document occurrences and zero missing references; occurrences are not
distinct-text or scientific-result counts.

| Public inventory | Count |
|---|---:|
| Canonical claims | 247 |
| Named finite native inputs | 552 |
| Quantified statement domains | 247 |
| Current frozen evidence entries | 189 |

The archived manifest has Git blob
`7555cf1cc9e02c5504e5464510cfab2f6934f912`. The claim, native-input and
source-graph SHA-256 values are reproduced in the machine receipt.
Quarantined or nonpublic material is outside this review and is not used.

The machine receipt assigns every one of the 247 canonical claims and
189 evidence entries an explicit rule. The allowed kinds are
`fixed_gauge`, `fixed_diagram`, `stable`, `bounded_census` and `non_family`.
Every source identifier appears exactly once; any unclassified entry
stops the checker. Full original claim and evidence metadata accompany
the rules, including statements with no primitive-family construction.
The scope of the machine comparison is `SU(N)` with `N>=5`. Smaller
ranks, same-gauge fixed-family intersections, unknown rules and unresolved
intersections fail closed. The `complete_classification` field means that
all frozen source entries have been assigned their declared scope; it is
not a certificate that a future candidate is independent of them.

A bounded historical census must be compared with **every Taylor-related
component**, not just the pure component's physical level. A diagram with
a nonzero specialization to two even dotted directions has at most two
rows. Each odd flavour label occurs at most once in each row, so the three
flavours occupy at most six boxes. Since the physical level equals three
times total Taylor degree minus total flavour degree, every component has
level at least `3*total_degree-6`. The machine rules use that lower bound
and include the partial historical endpoint, including level 30 at five
colours. Degree-raising descendants still require the complete parent
certificate. If strict separation by this bound does not hold, the
bounded-census intersection remains unresolved.

## What is and is not a registered family

The protocol identifies products, descendants, field or gauge
isomorphisms, representative changes, and rank or parameter substitutions
**within one proved construction**. Splitting a construction's domain
never creates another family. A pattern inferred from two different
finite-rank results is not itself such a proved construction.

The complete public metadata include these relevant possibilities:

| Registered item | Exact scope relevant to this review |
|---|---|
| `SU3-F1` | Fixed gauge algebra `SU(3)`, native flavour-first weights `(n+4,4,4,0,0)`, length `n+7`, integers `n>=3` |
| `SU3-B1` | Fixed gauge algebra `SU(3)`, native flavour-first weights `(n+5,5,4,0,0)`, length `n+8`, integers `n>=3` |
| Orthogonal first family | Orthogonal gauge algebras, even source and target length `2*p`; the rank parameter is part of this orthogonal construction |
| Uniform unitary saturated-flavour theorem | All `SU(N)`, with letter length equal to one saturated flavour degree; its generators are Taylor coefficients of ordinary traces of powers `2,...,N`, hence specialize from stable rank |
| Historical `SU(5)` frontier | Complete through physical level 28, with the explicitly listed partial level-29 and level-30 domains; this is an aggregate census, not a rectangle-family construction |
| Pure-dotted seven-letter rectangle | Fixed diagram `(5,5)`, fixed length `7`; one copy at `SU(3)`, zero at every higher unitary rank |
| Pure-dotted nine-letter rectangle | Fixed diagram `(6,6)`, fixed length `9`; one copy at `SU(4)`, zero at every other unitary rank |

The baseline has no primary pure-dotted input at letter length eleven.
The metadata at `(0,0,0,7,7)` have even-length orthogonal or exceptional
Cartan-power targets. Mechanically generated adjacent or correction slots
are not primitive-class assertions. Their presence must be retained and
interpreted with their original gauge algebra, length and proof status.

The 189-entry evidence ledger adds the two rectangle classifications and
their derivative descendants, but contains no proved unitary primitive
construction with simultaneous parameter formulas `(N+2,N+2)` and length
`2*N+1`. The later entries entitled **Taylor degrees thirteen and
fourteen**, **eleven additional rotations**, and **degree-fourteen
products** concern the explicitly stated `SU(3)` and `SU(4)` windows.
An ordinal count of diagrams or a total Taylor degree is not a new
letter-length-eleven class.

There is therefore no registered eleven-letter rank member of a proved
pure-dotted rectangle family that automatically disqualifies an unseen
`SU(5)` search. This conclusion is relative to the specified public
project inventory. It makes no external-literature novelty claim and
does not infer that a new class exists.

## Fixed diagrams do not lift to larger unitary ranks

The public seven-letter calculation at diagram `(5,5)` has the following
complete middle-space bounds in negative conjugation parity:

| Colours | Middle dimension | Incoming rank | Outgoing rank | Cohomology |
|---:|---:|---:|---:|---:|
| 4 | 1157 | 683 | 474 | `1157-683-474=0` |
| 5 | 1291 | 726 | 565 | `1291-726-565=0` |
| Stable, attained at 6 | 1292 | 726 | 566 | `1292-726-566=0` |

The public nine-letter calculation at diagram `(6,6)` gives:

| Colours | Middle dimension | Incoming rank | Outgoing rank | Cohomology |
|---:|---:|---:|---:|---:|
| 3 | 141 | 108 | 33 | `141-108-33=0` |
| 4 | 720 | 470 | 249 | `720-470-249=1` |
| 5 | 1081 | 649 | 432 | `1081-649-432=0` |
| 6 | 1131 | 666 | 465 | `1131-666-465=0` |
| Stable, attained at 7 | 1133 | 666 | 467 | `1133-666-467=0` |

The lower bounds and native derivative controls are inherited published
receipts, not new executions in this preparatory review. The complete
adjacent spaces attain their stable dimensions at the stated ranks.
Block restriction preserves the same trace words and is surjective;
dimension equality makes it an isomorphism on these spaces and proves
the unbounded zero tail. At two colours negative conjugation is absent
because conjugation is inner.

A closed lift of the nonzero four-colour nine-letter class to five or
more colours would be exact there and restrict to an exact four-colour
class, contradicting its published nonzero detector. The same reasoning
applies to the three-colour seven-letter class. Applying chain-map
symmetries or translations, or multiplying an exact class by a closed
one, preserves exactness. These fixed-diagram constructions consequently
do not produce nonzero larger-rank descendants merely by evaluating
their trace formulas at a different matrix size.

This argument does not exclude a different diagram and different length
at a larger rank. Registering a uniform construction that changes these
parameters would require an actual formula and proof valid across its
declared rank domain. Neither of the two fixed-diagram classification
receipts supplies that proof.

## What a later successful trial must still establish

The uniform stable theorem in `STABLE_PURE_DOTTED_PROOF.md` excludes the
entire negative stable image at every pure-dotted weight. It is separate
from the old finite `(6,6)` connected-complex computation. The same note
gives the exact Cartan degree bound for all translation parents and the
criterion for a complete finite block to inherit stable vanishing.

A prospective seed still needs native rational closure, a nonzero
detector, and one common detector or full linear-algebra certificate
against the **joint** span of every admissible proper product,
translation, already accepted primitive family and boundary. The trial
must cover all actual lower factors and parents or prove their absence;
registry absence by itself does not do this. An unbounded theorem about
the stable complex proves no finite-colour class is nonzero. The formal
all-order lift decision and its full incoming-source cutoff are separate
requirements.

## Public references

- [Frozen claim ledger](https://github.com/lbotao399-stack/quantum-lifts-results/tree/d6ac4814ca39420459faee1a7ed07fa4c5fe7871/research-roadmap/claim-ledger)
- [Frozen current evidence ledger](https://github.com/lbotao399-stack/quantum-lifts-results/blob/2c179ab782dbd396d787e58889e9898ae41a17bd/research-roadmap/unified/evidence.json)
- [Seven-letter colour classification](https://github.com/lbotao399-stack/quantum-lifts-results/blob/f21ba2ad842f7399c5361aa3732d470e933e5d43/algorithms/su_full_jet_census_20261206/README.md#disappearance-of-the-rectangle-at-four-and-all-higher-colours)
- [Nine-letter colour classification](https://github.com/lbotao399-stack/quantum-lifts-results/blob/41f84cb97974c26c0c6fbeeefb50176c8fdee944/algorithms/su_full_jet_census_20261206/README.md#the-nine-letter-rectangle-at-every-colour)
- [Uniform unitary saturated-flavour theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9/algorithms/dual_singlets_20261118/unitary/README.md)
- [Earlier polarized stable-colour argument](https://github.com/lbotao399-stack/quantum-lifts-results/blob/4e33ed270df6310b46e9e55fe4b47472251a52a7/algorithms/su_full_jet_census_20261206/README.md#stable-colour-and-the-proper-product-quotient)
