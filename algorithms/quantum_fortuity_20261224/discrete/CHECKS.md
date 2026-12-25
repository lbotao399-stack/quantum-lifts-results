# Reproducing the three finite gaugings

[Counts](README.md) · [Second partners](PARTNERS.md) · [Physical assumptions](PHYSICAL.md) · [Pinned inputs](inputs.sha256) · [Transcript](receipt.txt)

From the repository root with Python 3.13 and python-flint, run

~~~sh
python3 -B algorithms/quantum_fortuity_20261224/discrete/verify.py --check
~~~

[The driver](verify.py) checks SHA-256 digests of the local programs and their shared inputs, verifies the finite anomaly congruences over a full period and runs the calculations serially with assertions enabled. Omit `--check` for incremental output. Arithmetic is rational, using integer elimination with denominators cleared by column. No cluster data enter these tests.

## Proper products

[centre.py](centre.py) uses the [full row construction](../traces18.py) and [ordered matrices](../ordered18.py). It computes the invariant contributions for the common and opposite phases. The individual phase triples are perturbative labels. At level 18 the common action fixes them all, while opposite phases retain only the three diagonal triples.

* The first two output tuples correspond to the undotted and first dotted projections. In order they give the quotient after extension and translations, the dimension after also removing products of final survivors, its intersections with products of tree factors and with products of factors through first order, and its intersection with the first-order ancestor span. The four-colour states used to test extension are final survivors throughout.
* The [projected kernels](../composites/classify.py) on the dotted row include an ancestor starting with an undotted finite identity. The full-space [independence argument](../CENSUS.md#removing-all-proper-products) for the leading products also applies to these phase restrictions. Products of the allowed factor phases form a subset of the independent columns after choosing lower bases adapted to the phase actions. Higher rows are exhausted by translations.
* The [lower-factor calculation](../products18.py) is rerun with invariant input phases. Each candidate product is formed only after solving the factor equations to the specified depth. Intersections are computed by carrying survivor coordinates through elimination and by an independent codimension calculation.
* The correction tuple gives ranks of the universal first images after evaluation, all finite first images, the first images of classical invariant products, the full correction denominator, the gain from all second partners, the gain from partners of ambiguous ancestors and the remaining gain. Target translations are checked to lie in the denominator. The second partners and alternative ancestors use [the explicit list](../partners18.py) and the [page test](../MATCHING.md#a-test-at-any-page).

## The exchange and the index

[exchange18.py](exchange18.py) projects every word, spin relation, trace relation and adjacent differential to exchange coinvariants on each diagonal phase. Averaging identifies coinvariants and invariants. The six different permutations of $120$ form three pairs of isomorphic spaces, each contributing one entire copy. Ranks are taken after the projection. Dividing the full rank by two would count fixed vectors incorrectly.

For each sign, the totals tuple lists three four-colour primary ceilings, the finite grade-seven cohomology, three large-colour primary ceilings, the universal grade-seven cohomology, the dimension outside the universal image and the translations in that quotient. The three ceilings use tree, first and second constraints successively.

The full-space [grade-six calculation](../CENSUS.md#the-ordered-matrix) with the direct second term proves zero additional incoming rank beyond the first differential. Exact projection preserves this vanishing. The grade-seven and grade-eight increments are calculated again in the invariant spaces. The same applies to the [translation and specialization arguments](../INDEX.md#bounds-on-primary-spaces). In particular the colour weighting commutes with exchange. A nonzero minor at colour parameter four before identities gives a nonzero rational minor at all sufficiently large dimensions. The exchange restriction of the universal grade-seven kernel extends regularly by averaging [the regular lifts](../CENSUS.md#why-specializing-the-colour-works).

For the signed count the program independently sums the [twined colour characters](../twined.py). Exchanging the first two or last two flavours has the same trace by conjugacy. When resolving opposite charges it uses the first two flavours, which are exchanged. No separate instanton conservation of each perturbative phase is assumed.

[lower.py](lower.py) solves all lower magnetic spaces with trace identities. It checks the subtraction of translations twice, by differentiating the actual cycles and by inverting the descendant character. [products9.py](products9.py) restores the two finite symmetry projections on each level-nine factor before multiplying. It checks disjoint block supports and the rank in each block modulo the whole translation span, and tests the residual charges of all possible positive-sign factors. The physical statements additionally require the [weak-window and comparison inputs](PHYSICAL.md#physical-hypotheses).
