# Complete level-29 second-page charge-chain exclusion

**Result:** the induced second differential in the registered SU(3) chain
`(1,0,7,4,2) -> (2,1,6,3,1) -> (3,2,5,2,0)`
is zero at every source length and in both conjugation parities. This is a full negative second-page map decision, not a classical cohomology census or a positive lift. Canonical score change: **0**.

## Exact native reverse Ward extension

The native identity is

$$\{Q_2,\bar P_0\}+\{Q_1,\bar P_1\}=0.$$

The inherited [seven-slot identity](../su3_second_reverse_ward_20261207/README.md) and [universal colour proof](../su3_second_reverse_ward_20261207/UNIVERSAL_COLOUR.md) supply the lower-degree symbols and the exhaustive colour-graph inventory. The new computation checks exact degrees 8, 9, 10; every sorted admissible Taylor multiset of two or three inputs is included. Flavour shift (-2,-1,-2) for the chosen reverse shear excludes only identically impossible symbols. One-input symbols are identically zero. Disjoint odd operations cancel with their Koszul signs. After the complete two-input symbol vanishes, the three-input test detects the entire remaining connected symbol, with no omitted higher arity.

| Exact degree | Pair/triple label multisets | Full native colour assignments | Production tested assignments | Production rational equations | Independent rational equations | Defects |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 26 / 432 | 221568 | 1310 | 56516 | 29910 | 0 |
| 9 | 45 / 1089 | 558208 | 3287 | 200494 | 107179 | 0 |
| 10 | 75 / 2372 | 1215680 | 7147 | 584030 | 314770 | 0 |
| Total | 146 / 3893 | 1995456 | 11744 | 841040 | 451859 | 0 |

The tests are exact, not statistical sampling or cochain projections. Each fixed input/output Taylor coefficient belongs to the six-dimensional universal five-leg tree span or the one-dimensional universal three-leg loop span. The production inputs are the metric-lowered versions of the published determinant-128 tree probes and nonzero triangle probe. In the native colour labels these are triples (2,0,2), (2,2,0), (2,4,0) and pair (2,0). All output polynomial coefficients are retained; hence every output metric contraction is zero, including the graded polarizations for repeated output labels. Identically zero repeated odd-coordinate inputs require no separate check. The faithful evaluation map on the entire universal tensor span has trivial kernel. This certifies the full colour identity without constructing or applying a projector.

An independent direct-matrix implementation uses scaled dual matrices, trace contractions rather than structure-constant sums, separate graded canonicalization, and a different input triple (2,5,1) and pair (4,1). The six tree evaluations on the corresponding lowered input triple have determinant -9; the triangle evaluation is 3. It checks all 4039 new label multisets with all output coefficients. It shares only the pinned native Taylor/Grassmann kernels and the first-order rational packet. The degree-five exhaustive production control reproduces all 2048 native inputs and 12288 equations; both new implementations also replay the relevant inherited controls. The exact coefficient hashes, resource receipts, and failed pre-computation runs are retained in [production_receipts.json](production_receipts.json) and [independent_receipts.json](independent_receipts.json).

Production: [run 49094214249](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49094214249). Independent: [run 49094410187](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49094410187). Every required job completed successfully. Earlier CI attempts failed on a syntax typo and a missing dependency, before making a mathematical assertion. They are not counted as successful trials.

## First-order compatibility

The registration initially anticipated extending the nine-slot first reverse Ward certificate. The repository already contains the [twelve-slot certificate](../su_full_jet_census_20261206/README.md#twelve-slot-reverse-taylor-identity-and-the-first-differential), with 1418446 SU(3) rational equations and an independent 2349916-equation SU(4) replay. The native input hashes agree. All 2560 nonzero coefficients through degree nine, and all implicit zeros, agree exactly with the degree-twelve packet. The additional nonzero coefficient counts at degrees 10, 11, 12 are 1486, 2054, 2757. This compatibility was checked in both CI runs by [compatibility.py](compatibility.py). In the second-order compositions through ten active slots, only first-order coefficients through nine are needed; the first-order identity used separately for page descent is valid through twelve. No coefficient was fitted or altered.

## Full quotient descent

For an arbitrary first-corrected cycle,

$$Q_0O_0=0,\qquad Q_1O_0+Q_0O_1=0,$$

the inherited first-order identity on gauge invariants and the new second-order identity give the first-corrected reverse shear

$$\bar P_0O_0,\qquad \bar P_1O_0+\bar P_0O_1,$$

and the exact equation

$$
Q_2\bar P_0O_0+Q_1(\bar P_1O_0+\bar P_0O_1)
=-\bar P_0(Q_2O_0+Q_1O_1)-Q_0\bar P_1O_1.
$$

This holds for every homogeneous addition to the first correction. The first-order descent also respects every incoming first-page image; the gauge remainder vanishes on invariant polynomials. We use the inherited full polynomial Taylor module and quotient descent of the [previous column certificate](../su3_to80_20261213/README.md), not an individual chosen cohomology representative.

For source degree 14 and source length L, an active triple has at most 17-L slots; first-correction pairs have at most 16-L; the incoming first-page source boundaries (degree 15, length L) have at most 17-L. All corresponding target-page bounds are no larger. The bounds are independent of the weight inside a Taylor module.

| Source length | Target length | Active triple bound | Complete source | Complete first corrections | Complete target | Rank of induced second map |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 6 | 10 | 714 | 3046 | 15096 | 0 |
| 8 | 7 | 9 | 7655 | 32786 | 58769 | 0 |
| 9 | 8 | 8 | 30835 | 128679 | 110351 | 0 |

Dimensions are the native finite-colour cochain counts, not cohomology or lift ranks. All finite-colour relations hold in the invariant polynomial algebra. The full quotient argument is independent of the multiplicity of any irreducible summand. The inherited complete highest-weight enumeration allows only the five target diagrams (7,5), (6,6), (6,5,1), (5,5,2), (5,5,1,1) for the degree-14 to degree-12 shift (2,2|-2,-2,-2). Each has at most four rows. An odd label appears at most once in each row of a polynomial semistandard supertableau; the target weight requires five copies of one odd label. Thus its entire possible image weight space is absent. The same inherited independent highest-weight/Jacobi--Trudi verification applies unchanged.

The three new zero columns together with the five previously decided columns (source lengths 10 through 14) exhaust the entire source, since a letter contains any given odd Taylor label at most once and contains at least one slot. Therefore source lengths below 7 or above 14 do not exist. The second differential is zero on the full registered native charge chain of 1513819 cochains (245809 + 894075 + 373935); this does not assert that those cochains all survive, or decide all other orders.

## Further exact exclusions and continuation

The same reasoning covers every routed degree-14 source with an odd multiplicity at least seven and degree-12 target with an odd multiplicity at least five, independently of its source length distribution. The [route update](route_update.json) identifies four previously unresolved rotation orbits, including the registered one: source weights (1,0,7,4,2), (2,0,7,3,2), (1,0,7,3,3), (1,1,7,3,2). Their full second-page ranks are zero, accounting for 36 raw charge arrows in the archived routing convention. The three earlier Cartan exclusions remain untouched. Fourteen of the eighteen previously unresolved routed orbits remain.

The smallest remaining routed chain is (1,0,6,5,2) -> (2,1,5,4,1) -> (3,2,4,3,0), with 2628836 native cochains. It may need an eleven-slot identity; it is not decided here. The F4 scalar and ghost deletion calculation is being handled separately on the already active native-corrections branch. No F4 augmented row-space or fourth-order decision is claimed here. No protected physical product, instanton, chaos, positive second differential, or score gate is changed.

## Reproduction

From repository root with the pinned runtime dependencies, run:

```sh
python -B algorithms/su3_ward_full_chain_20261213/compatibility.py
python -B algorithms/su3_ward_full_chain_20261213/domain_audit.py
for d in 8 9 10; do
  python -B algorithms/su3_ward_full_chain_20261213/second_probe.py --degree "$d" --output "/tmp/ward-$d.json"
  python -B algorithms/su3_ward_full_chain_20261213/independent_probe.py --degree "$d" --output "/tmp/independent-$d.json"
done
```

Compare exact counts, completion statuses, and composite hashes with the archived receipts; resource timings naturally vary. The two branch-scoped CI workflows give the exact dependency and checkout manifest.
