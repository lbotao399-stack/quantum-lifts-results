# Independent review of the frozen public novelty comparison

Date: 2026-12-04. Scope: the public project inventory frozen at
`19cd8718b752b04104d6ff0becee42d580b27ca3`, including its linked public
manuscript. This is a review of the proposed **one-member** Sp(4)=USp(8)
domain, not a claim of priority in the literature and not an award of F-C04.
No quarantined or private material was consulted.

The candidate parent has the registered dotted-first weight
`(1,1,7,2,2)`, length 11 and total Taylor degree 13. The companion weight is
`(3,3,7,0,0)` at the same length and Taylor degree. The corresponding
physical levels are 28 and 32. These are the existing repository conventions.

## Conclusion and exact limitation

The 13 semantic decisions in `novelty_review.json` agree with the original
public statements reviewed below. No reviewed, previously accepted
construction supplies this Sp(4) nonterminal module, and no proved
rank-parametrized symplectic threshold family in the frozen inventory
already includes the proposed parent. This conclusion does **not** follow
from an absent tuple: the 71 occurrences of the parent tuple in the native
index are retained and their gauge groups, lengths and meanings were checked.

The old Sp(2) and Sp(3) thresholds suggest the proposed charge pattern but
do not prove a Sp(4) member. A one-member construction is explicitly allowed
by F-C04 and would earn only that gate. It would not establish a uniform
Sp(N) family or a new perturbative-lifting result.

The novelty comparison is only one acceptance condition. A nonzero explicit
parent, exact finite-rank closure, non-exactness, fortuity, and a separating
witness against the **joint** span of all proper products, descendants and
accepted families remain necessary. In particular, a tuple mismatch is not
an exclusion of a product or descendant. The independent primitive proof
must retain the stable-image space, both degree-12 translation predecessors,
and the actual parent transport. This document does not certify those
calculations or infer that an unfinished calculation vanishes.

## Original-source semantic checks

1. **The old symplectic thresholds are isolated fixed-rank results.**
   The frozen supplement, section “SO(2N+1), Sp(N) and S-duality”, lists
   Sp(2) at flavour-first `(3,2,2;1,1)`, length 7, and Sp(3) at
   `(5,2,2;1,1)`, length 9. Its displayed rank-dependent first-lift formula
   is explicitly for SO(2N+1), with N=3,4,5; it is not a symplectic
   threshold construction. The same section records Sp(4) comparisons but
   no positive fortuitous Sp(4) threshold. Changing the gauge rank is not
   a Taylor-variable symmetry or an operation on a fixed-rank cohomology
   space. [Frozen supplement](https://github.com/lbotao399-stack/quantum-lifts-results/blob/19cd8718b752b04104d6ff0becee42d580b27ca3/supplement/supplement.tex).

2. **The known omega family has the wrong fixed degree, and its Sp(4)
   member is proved zero.** The rank-persistence theorem fixes
   dotted-first `(3,3,5,0,0)`, length 9, for every rank. At Sp(4), its exact
   equality is `2870 - 1672 - 1198 = 0`. Source injectivity and the
   embedded outgoing minor extend this zero result to every rank at least
   four. The proof explicitly disclaims other charges, products and
   quantum maps. It does not supply a positive member at length 11.
   [Rank-persistence theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/19cd8718b752b04104d6ff0becee42d580b27ca3/algorithms/fortuitous_duals_20261123/rank_persistence/README.md).

3. **The matching parent tuple is real, but belongs to Sp(3)/SO(7).**
   The old omega packet constructs a Sp(3) length-9 class and lowers it to
   `(1,1,5,2,2)`. Its physical-grade orbit also contains flavour-first
   `(7,2,2;1,1)` at length 11. The gauge groups of those rows are Sp(3)
   and SO(7), not Sp(4). The supplement's stated cohomology/Cartan counts
   in that orbit are retained; they are not discarded as absent. Neither
   source constructs a rank-parametrized extension to the new group.
   [Old omega packet](https://github.com/lbotao399-stack/quantum-lifts-results/blob/9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9/algorithms/dual_singlets_20261118/sp3_omega/README.md).

4. **The rank-four packet is terminal.** Its USp(8) statements concern
   the full level-30 terminal grades, the vanishing of the fifth pure
   gaugino power, and injectivity of the terminal Cartan restriction.
   The positive extra classes and incoming first actions in that packet
   belong to SO(9) or SO(8). The proof of the symplectic terminal statement
   reduces products to at most four traces and separates those products
   on the Cartan. It does not exhibit a length-11, Taylor-degree-13
   Sp(4) fortuitous class. [Rank-four packet](https://github.com/lbotao399-stack/quantum-lifts-results/blob/03fc9a5d8a68a1b70072242a0770335df1d862d3/algorithms/dual_singlets_20261118/rank_four/README.md).

5. **The general theorems do not create a hidden Sp(4) seed.** The Gram
   theorem and its symplectic Cartan-injectivity corollary concern the
   terminal component, where Taylor degree equals letter length. The
   additional one-second-jet injectivity theorem is SU(2)-specific. The
   all-group perturbative Cartan-image theorem constrains differentials
   under its stated hypotheses and does not classify the present
   classical primitive quotient. The uniform saturated-flavour family
   is a unitary-group statement. The universal excess-two Ward theorem
   is a vanishing theorem for a second differential below 12 Taylor
   slots; it is neither a positive Sp(4) construction nor a calculation
   at the registered Taylor degree 13.
   [Gram theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/19cd8718b752b04104d6ff0becee42d580b27ca3/notes/Gram_determinants_commuting_schemes.tex),
   [one-second-jet theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/0b2e1a6724361fb2666089bfbe0c1a36a23d48a1/algorithms/dual_singlets_20261118/su2_one_second_jet/README.md),
   [Cartan-image theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/0b2e1a6724361fb2666089bfbe0c1a36a23d48a1/algorithms/perturbative_cartan_targets.md),
   [unitary theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9/algorithms/dual_singlets_20261118/unitary/README.md),
   [excess-two theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/3843a42d05f064b9fb855571c03917707dee9a20/reviews/independent-g2-and-r007/excess-two-ward/README.md).

6. **The partial census is not an absence proof.** The old Sp(4)
   level-28 census is partial: 12 of 116 sectors, with 442 counted
   classes. It advertises no positive fortuitous Sp(4) family, but cannot
   prove that an unlisted sector is empty or was never computed. The
   separate nonperturbative frame-bound row has the explicitly smaller
   range `j <= 19` and a zero forced-lift lower bound; that is not an
   exact physical-cohomology comparison at levels 28 or 32.
   [Root census](https://github.com/lbotao399-stack/quantum-lifts-results/blob/19cd8718b752b04104d6ff0becee42d580b27ca3/README.md),
   [frame-bound ledger](https://github.com/lbotao399-stack/quantum-lifts-results/blob/19cd8718b752b04104d6ff0becee42d580b27ca3/nonperturbative-lift/sources/claude/ledger.tex).

7. **The linked Fortuity manuscript does not identify this module with
   an old fusion family.** Its sections 6.1–6.7 construct the orthogonal
   SO(7), SO(9), SO(11) BMN family and describe its brane fusion. The
   compared USp(2N) slots have zero non-graviton count. The fusion
   statement explicitly explains the absence of this tower in the
   symplectic comparison. The full-letter calculation covers SO(7) and
   USp(6), levels 18–22. None of these statements is a full-jet Sp(4)
   construction at the registered weight. The manuscript's later open
   problems include symplectic thresholds beyond its BMN coverage.
   [Pinned linked manuscript](https://github.com/davidsd/fortuity-ai/blob/4256f207986029540060fb44dd494746828f65ce/summary/fortuity-summary.tex).

## Authentication and replay boundaries

The inventory consists of 764 document occurrences, of which 749 are git
documents, with 255 distinct texts. All 764 stored text SHA-256 digests were
independently recomputed and matched. The frozen manifest records 7,374
reachable references and zero missing references. The native-input review
retains 49,901 weight occurrences, including all 71 parent-tuple occurrences.
These counts measure audit coverage; they are not scientific discovery
counts. The primary comparison receipt contains the exact source scopes
for every retained matching record.

The reviewed script and receipt have SHA-256:

| Input | SHA-256 |
| --- | --- |
| `novelty_parent.py` | `851ff53579fa5f2472980aa98256eeac5f043c6fc76b9345f0de4720b3cdd12e` |
| `novelty_review.json` | `812727b80bf30a6e711d50fb3947a8cd6aa84092ad56b5ed1412227814817109` |
| `research-roadmap/claim-ledger/ARTIFACTS.json` | `63307702f9abd31f858970bc98e34ee4d9c3d593b89cc9b8928c751ce7637dd8` |
| linked Fortuity manuscript | `df5ffcdb1b1f78b5cda8791e044d32edc4f05f8518b452687481eed38688f97c` |

The linked manuscript's git-blob hash was independently recomputed with
the git blob header and is
`7a6f2e1d5c21831db92f089dae2870a200f1852c`. The archive chunk hashes,
compressed and uncompressed hashes, and extracted public-source hashes
were checked before reading the frozen originals. The archive's explicit
baseline, rather than the changing current main branch, determines scope.

`novelty_parent.py` replays authentication, completeness counts, retained
matches and the pinned source associations. Its 13 semantic decisions are
reviewed mathematical readings of those sources; a string-matching program
alone cannot prove them. No new SU(2), Sp(1) or SO(3) research scan was run.
