# Bounded routing for the remaining three-colour second differential

This is a read-only calculation from existing public character tables and exclusion certificates. It establishes neither a positive second differential nor new score credit. No native solver, projection, or timing experiment was run.

Every charge tuple below lists the two dotted charges followed by the three flavour charges, in the order `n_plus, n_minus, theta_1, theta_2, theta_3` used by the census.

## Smallest complete charge chain under an explicit size measure

The historical level-29 and level-30 inventories contain 72 and 84 ordinary-charge pairs. Sorting the two dotted charges and the three flavour charges within each source gives 22 charge orbits. The later Taylor-arrow inventory retains 21 second-order rotation arrows: the orbit represented by `(1,0,9,2,2)` is absent. The existing Cartan certificate excludes three further arrows, leaving 18 in that inventory. The narrow-target reverse Ward certificate protects its specified `(3,3,3,3)` Taylor summand; it is not used here to remove an entire ordinary-charge block containing other summands.

Among those 18 arrows, minimize the sum of **every finite-colour cochain in all three ordinary charges**, including every letter length and both conjugation parities. The unique smallest chain is at physical level 29:

`(1,0,7,4,2)` → `(2,1,6,3,1)` → `(3,2,5,2,0)`.

Its complete cochain dimensions are

`245809 + 894075 + 373935 = 1513819`.

Before imposing the finite-colour trace relations, the corresponding complete stable trace dimensions are

`4484037 + 9581670 + 2411616 = 16477323`.

The first and last charges are the proposed second-order source and target. The middle charge contains all first corrections and their homogeneous ambiguities. The predecessor charge `(0,-1,8,5,3)` and successor charge `(4,3,4,1,-1)` have a negative entry. Thus this charge chain has exactly three nonnegative charges; it has not been truncated from a longer admissible chain. Its source orbit contains 12 of the historical 72 level-29 ordinary-charge pairs.

The selection measure is exact cochain count, not measured cost or nonzero cohomology. None of these three charges appears in the latest complete classical-charge certificate table. In particular, this routing does **not** establish a classical source class susceptible to lifting, its survival to the second page, or a nonzero second differential. Those are the remaining scientific calculations.

## Complete dimensions by letter length

Each entry sums both conjugation parities. The accompanying JSON also records the two parities separately. All three spaces are zero at lengths zero through four; the source is zero above length 14, the middle above 13, and the target above 12.

| Letter length | Source, finite colour | Middle, finite colour | Target, finite colour | Source, stable traces | Middle, stable traces | Target, stable traces |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0 | 0 | 1405 | 0 | 0 | 1960 |
| 6 | 0 | 3046 | 15096 | 0 | 5564 | 28332 |
| 7 | 714 | 32786 | 58769 | 1876 | 87103 | 157120 |
| 8 | 7655 | 128679 | 110351 | 31603 | 523408 | 447929 |
| 9 | 30835 | 250124 | 110708 | 204630 | 1612211 | 720768 |
| 10 | 63259 | 266325 | 59800 | 678610 | 2798938 | 663099 |
| 11 | 73490 | 158079 | 16141 | 1267842 | 2771989 | 325928 |
| 12 | 49259 | 48918 | 1665 | 1351294 | 1462968 | 66480 |
| 13 | 17870 | 6118 | 0 | 767649 | 319489 | 0 |
| 14 | 2727 | 0 | 0 | 180533 | 0 | 0 |
| **Total** | **245809** | **894075** | **373935** | **4484037** | **9581670** | **2411616** |

These are full ordinary-charge dimensions, not multiplicities after selecting rotation highest weights. This distinction is necessary for a continuation that retains all literal equations.

## Concrete next calculation and existing driver limitation

For every source letter length, the next calculation must retain the complete classical closure equation at the source, the complete first-correction equation in the middle charge, and the complete second-order obstruction in the target. The first correction has one fewer letter than the source. The second correction has two fewer. All homogeneous first corrections, all classical boundaries, and the first-order images from the middle charge must be included when deciding the second-page map. A nonzero raw quantum matrix entry alone does not establish a positive second differential.

The existing implementation reference is `algorithms/su_full_jet_census_20261206/filtered_levels.py`: its `action`, `charge_column`, `total_map`, and `check_rank_increments` functions show the native actions and complete coupled-rank checks. Its public `run` entry point rejects levels above 17, and it explicitly calls `parity_projection`. The classical frame builders in `low_levels.py`, `rotation_minors.py`, and their native dependencies also use projected frames. **These historical drivers are not permitted continuation commands under the user's prohibition on projections.** A continuation must solve the full literal constraints without constructing a projector, and must preserve the complete dimensions above. This routing has not established a ready-to-run projection-free solver for this chain.

The separate wide-target attempt in `algorithms/su3_second_reverse_ward_20261207/WIDE_ATTEMPT.md` produced no completed frame, rank, Cartan-kernel certificate, or positive second differential. It supplies no result for the chain selected here. No claim is transferred from that interrupted run.

## Reproduction and inputs

From the repository root:

```sh
python -B algorithms/performance_completion_20261212/route_second_order.py --output algorithms/performance_completion_20261212/second_order_route.json
```

This command reads the archived data, verifies charge shifts, checks the equality of complete dimensions under every recorded dotted and flavour permutation, ranks all 21 stored arrows, and writes the receipt. It does not import the native engine or any projection constructor.

The receipt records SHA-256 hashes for these existing inputs:

- `algorithms/su_full_jet_census_20261206/data/su3-cochains.csv.gz`
- `algorithms/su_full_jet_census_20261206/data/su3-degree11-complete.json`
- `algorithms/su_full_jet_census_20261206/data/su3-taylor-page-indices.json`
- `algorithms/su_full_jet_census_20261206/data/su3-graviton-page-bounds.json`
- `algorithms/su_full_jet_census_20261206/data/su3-two-degree14-rotations-charges.json`

The existing zero-map proof is in `algorithms/su3_second_reverse_ward_20261207/README.md`; its scope is independently explicit in `decide_narrow_target.py`. The complete per-length dimensions and ranked candidate inventory are in `second_order_route.json`.
