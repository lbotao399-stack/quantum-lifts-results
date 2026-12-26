# Reproduce a calculation

[Results by group](README.md) · [Code catalogue](../algorithms/README.md) · [Table catalogue](../data/README.md)

All commands below start at the repository root. Read the requirements in the linked calculation before running a full rank computation.

## Test the separated states and their second obstruction

The [four-colour Ward calculation](../algorithms/quantum_fortuity_20261224/ward/CHECKS.md) uses Python 3.13 and python-flint. It compares all five checks with the [full transcript](../algorithms/quantum_fortuity_20261224/ward/receipt.txt).

~~~sh
python3 -B algorithms/quantum_fortuity_20261224/ward/verify.py --check
~~~

## Test the broken flavour currents

The [four-colour calculation at level twelve](../algorithms/quantum_fortuity_20261224/protected/CHECKS.md) uses Python 3.13 and python-flint. It compares all ten tests, including the matrix Jacobian and the torus-refined index, with the [archived transcript](../algorithms/quantum_fortuity_20261224/protected/receipt.txt).

~~~sh
python3 -B algorithms/quantum_fortuity_20261224/protected/verify.py --check
~~~

## Count generators after finite flavour gauging

The [level-18 calculation](../algorithms/quantum_fortuity_20261224/discrete/CHECKS.md) uses Python 3.13 and python-flint. The check compares the complete run with the [recorded transcript](../algorithms/quantum_fortuity_20261224/discrete/receipt.txt). Omit `--check` for progress by charge sector.

~~~sh
python3 -B algorithms/quantum_fortuity_20261224/discrete/verify.py --check
~~~

## Test whether a neutral primary extends in colour

The [baryon current calculation](../algorithms/quantum_fortuity_20261224/baryons/README.md) uses Python 3.13 and python-flint. It checks seven calculations, including gauge integrals and current matrix elements. Compare with the [exact output](../algorithms/quantum_fortuity_20261224/baryons/receipt.txt).

~~~sh
python3 -B algorithms/quantum_fortuity_20261224/baryons/verify.py
~~~

## Verify the two-graviton tower

For [the three-colour lift at level 72](../algorithms/su3_residue_20261224/README.md), run the following command with Python 3.11 or later, NumPy and python-flint. Compare the [pinned output](../algorithms/su3_residue_20261224/receipt.txt), including the exact determinants $560/9$ and $3762339840$.

~~~sh
python3 -B algorithms/su3_residue_20261224/check.py
~~~

For the [short product at the same level](../algorithms/su3_edge_20261224/README.md), add SymPy. The [pinned replay](../algorithms/su3_edge_20261224/receipt.txt) checks the polynomial extension, the length-eight restriction, the cubic on field strengths and the [original bound at level 70](../algorithms/su3_edge_20261224/EARLIER.md). The [new replay at 68 and 70](../algorithms/duality_20261225/diagonal/README.md#replay) includes the first correction and exact second ranks.

~~~sh
python3 -B algorithms/su3_edge_20261224/check.py
~~~

For the [dotted products at 73 and 74](../algorithms/su3_shears_20261224/README.md), run the following with Python 3.11 or later and python-flint. The [pinned output](../algorithms/su3_shears_20261224/receipt.txt) includes the two colour-rank tests, three coefficient pairings and the counts in the quotient by both total derivatives.

~~~sh
python3 -B algorithms/su3_shears_20261224/check.py
~~~

With Python 3.11 or later, NumPy and python-flint, run the [rank-two wall tests](../algorithms/root_collision_20261224/README.md) and [excited product tests](../algorithms/collision_multiplets_20261224/README.md).

~~~sh
python3 -B algorithms/root_collision_20261224/check.py
python3 -B algorithms/collision_multiplets_20261224/check.py
~~~

The [first receipt](../algorithms/root_collision_20261224/receipt.txt) includes simultaneous restrictions and the [second](../algorithms/collision_multiplets_20261224/receipt.txt) includes the determinant at level 78, total-derivative quotient and spin counts. The general proofs use the [pinned earlier block inputs](../algorithms/su3_collision_20261224/inputs.sha256).

## Read the two-loop witness

The [level-36 example](../algorithms/g2_d2_20261219/README.md) gives the weights and normalisation. The short test checks the two ordered terms and all four transpose tests. It skips the costly proof that the rank bounds are saturated.

~~~sh
(cd algorithms/g2_d2_20261219 && python3 -B -u verify.py --quick)
~~~

For the complete calculation run both commands below. Compare the ranks and duals with the [execution record](../algorithms/g2_d2_20261219/receipt.txt).

~~~sh
(cd algorithms/g2_d2_20261219 && python3 -B -u verify.py && python3 -B -u checks/run.py)
~~~

## Compare the two defining traces at rank two

Check the [elementary divisors](../algorithms/sp2_window_20261221/level32/divisors/README.md) by reading both full projection records and independently expanding the level characters. The second command rebuilds the 69 projections at both primes.

~~~sh
(cd algorithms/sp2_window_20261221/level32/divisors && python3 -BS review.py)
(cd algorithms/sp2_window_20261221/level32/divisors && python3 -Bu run32.py)
~~~

## Check restriction at a scalar collision

Verify the [two-loop defect](../algorithms/centralizer_20261222/TWO.md) using both full and charged matrices. The [order check](../algorithms/centralizer_20261222/POWERS.md) uses 139 multiplicity partitions and the earlier single-factor proofs. See the [record](../algorithms/centralizer_20261222/receipt.txt) for their replays.

~~~sh
(cd algorithms/centralizer_20261222 && python3 -BS two.py && python3 -BS exterior.py && python3 -BS offblock.py && python3 -BS powers.py)
~~~

## Check the G₂ first differential through 30

[The classical ranks](../algorithms/g2_window_20261221/RANKS.md) and [ordered kernel test](../algorithms/g2_window_20261221/ARROW.md) give 450 pairs. Run the decisive tests on both fields and the separate Python source with

~~~sh
(cd algorithms/g2_window_20261221 && python3 -Bu run.py decisive && python3 -Bu control.py)
~~~

## Count the SU(3) pair

The [ordered rows](../algorithms/su3_window_20261221/level36/data/fates.csv.gz) include both ends of the differential. This reads the published table with the Python standard library.

~~~sh
python3 -B - <<'PY'
import csv, gzip
fields = ('classical', 'd1_in_rank', 'd1_out_rank', 'surviving')
total = [0] * len(fields)
with gzip.open('algorithms/su3_window_20261221/level36/data/fates.csv.gz', 'rt') as f:
    for row in csv.DictReader(f):
        counts = [int(row[k]) for k in fields]
        assert counts[0] - counts[1] - counts[2] == counts[3]
        total = [x+y for x, y in zip(total, counts)]
assert total == [248278033, 1, 1, 248278031]
print(dict(zip(fields, total)))
PY
~~~

To regenerate the table, use the [singlet calculation and full census](../algorithms/su3_window_20261221/level36/README.md#reproduce). The [rank argument](../algorithms/su3_window_20261221/level36/RANKS.md) explains how the finite-field minors and rational bounds determine the dimensions.

## Count the SU(4) classes outside marked products

For the [complete signed table through 29](../algorithms/su4_window_20261221/README.md#replay) check the native dimensions and reconstruct the adjacent physical spaces.

~~~sh
(cd algorithms/su4_window_20261221 && python3 -Bu run.py --audit && python3 -Bu charges.py)
~~~

## Check the quantum product quotient

The [first command](../algorithms/su_quantum_20261221/review.py) checks every nonzero $SU(3)$ quotient row using the standard library. The next two rebuild [the bounds](../algorithms/su_quantum_20261221/RELATIONS.md) and [the positive-sign product](../algorithms/su_quantum_20261221/singlet/README.md).

~~~sh
python3 -B -S algorithms/su_quantum_20261221/review.py
python3 -Bu algorithms/su_quantum_20261221/run.py
python3 -Bu algorithms/su_quantum_20261221/singlet/run.py
~~~

## Inspect the two defining traces at rank two

The [rank-two extension through 32](../algorithms/sp2_window_20261221/level32/README.md#replay) includes all first images, the full Cartan test and both proper-product quotients.

~~~sh
(cd algorithms/sp2_window_20261221/level32 && python3 -Bu rebuild.py --audit && python3 -Bu checks.py && python3 -Bu mixed32.py)
~~~

The [rank-two replay](../algorithms/sp2_window_20261221/README.md#replay) covers all charges through 31. For the classical totals, singlet and mixed product alone, run

~~~sh
(cd algorithms/sp2_window_20261221 && python3 -Bu run.py --audit && python3 -Bu first.py && python3 -Bu mixed.py)
~~~

For the [last two Laurent relations](../algorithms/sp2_window_20261221/boundary/README.md) and the [ordered three-input term](../algorithms/sp2_window_20261221/boundary/SECOND.md), run

~~~sh
python3 -Bu algorithms/sp2_window_20261221/boundary/verify.py
~~~

## Compare all SO(7) and Sp(3) charges through 29

[The matrix calculations](../algorithms/so7_sp3_29_20261221/README.md#replay) rebuild both endpoint resolutions. To check the five quotient characters, product orders and possible physical partners using the standard library, run

~~~sh
(cd algorithms/so7_sp3_29_20261221 && python3 -BS review.py && python3 -BS products29.py && python3 -BS physical.py)
~~~

### First product zeros through 27

The short checks use the standard library. The [full replay](../algorithms/so7_sp3_window_20261221/README.md#replay) also constructs both endpoint sections, the diagonal restrictions and the product minors.

~~~sh
(cd algorithms/so7_sp3_window_20261221 && python3 -B -S compare.py && python3 -B -S saturation.py && python3 -B -S physical.py)
~~~

## Compare all SO(9) and Sp(4) charges through 33

The [level-33 replay](../algorithms/so9_sp4_33_20261221/README.md#replay) includes the full matrices. For a shorter check run

~~~sh
(cd algorithms/sp4_33_20261221 && python3 -B run.py --audit)
(cd algorithms/so9_sp4_33_20261221 && python3 -BS bounds.py && python3 -B run.py --audit)
~~~

The [two divisions and the quartic current](../algorithms/so9_sp4_marked_20261221/README.md#replay) determine the exact product ranks. Rebuild every charge using the two character calculations with

~~~sh
(cd algorithms/so9_sp4_marked_20261221 && python3 -BS weights.py && python3 -BS review.py)
(cd algorithms/so9_sp4_marked_20261221/common && python3 -BS signs.py && python3 -BS audit.py)
~~~

To verify the [common kernel through 33](../algorithms/so9_sp4_marked_20261221/common/README.md#replay), rebuild the seven-plane recipes and the two matching ideals. The last deletion minor must give 41 modulo 251 and 3 modulo 239.

~~~sh
(cd algorithms/so9_sp4_marked_20261221/common && python3 -Bu generate.py && python3 -Bu matching.py)
~~~

## Compare the exact rank-four product kernels through 31

The short checks use the committed physical weights and diagonal ranks. The [full replay](../algorithms/so9_sp4_window_20261221/README.md#replay) rebuilds the first images and both product tests.

~~~sh
(cd algorithms/so9_sp4_window_20261221 && python3 -BS saturation.py && python3 -BS physical.py)
~~~

## Compare all products in the spin sector

The [short classical check](../algorithms/so7_window_20261221/audit.py) uses only the standard library. The [full product check](../algorithms/so_sp_product_map_20261221/README.md#verification) includes both adjacent spaces, first remainders and the reverse Taylor identity.

~~~sh
python3 -B -S algorithms/so7_window_20261221/audit.py
(cd algorithms/so_sp_product_map_20261221 && python3 -Bu three.py && python3 -Bu relations.py && python3 -Bu shear.py)
~~~

## Check a duality prediction

The [protected comparison](../algorithms/so7_sp3_protected_pairings/README.md) separates the Cartan prediction from the two defining-matrix Wick calculations.

~~~sh
(cd algorithms/so7_sp3_protected_pairings && python3 -B verify.py | cmp - review.json)
~~~

The [rank-four test](../algorithms/sp4_product_20261221/README.md) reads the [SO(9) table](../algorithms/so9_window_20261221/README.md). The [higher-rank test](../algorithms/sp_product_family_20261221/README.md) checks both contact terms and the rank-five coefficient in two ways.

~~~sh
(cd algorithms/so9_window_20261221 && python3 -B audit.py)
(cd algorithms/sp4_product_20261221 && python3 -Bu run.py && python3 -B frame.py)
(cd algorithms/sp_product_family_20261221 && python3 -Bu run.py && python3 -B planes.py && python3 -B counts.py 12)
~~~

Run `python3 -Bu run.py` in `algorithms/so9_window_20261221` for a full rebuild of the orthogonal table.

## Check the programme score

~~~sh
python3 -B research-roadmap/score.py --self-test
~~~

The [scorecard](../research-roadmap/SCORECARD.md) follows the registered dependencies. This command checks the ledger and its controls. Each mathematical claim has its own proof and replay. The [earlier score](../research-roadmap/EVIDENCE.md#reproducing-the-earlier-benchmark) can still be reproduced separately.
