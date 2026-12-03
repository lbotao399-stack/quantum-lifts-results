# Numeric audit of the published SO/Sp tables

Pinned repository: `lbotao399-stack/quantum-lifts-results`.

Pinned commit: `c29c78dfa0dcb580f7572b0162c7ca2e2578fb83`.

Run `python audit_numeric.py` in this directory. The replay verifies the original
Git blob SHA-1 of every frozen input, parses 258 census rows for ten groups, and
writes `numeric_audit.json`. This is an arithmetic audit of published tables. It
does not replay the original cochain matrices or supply new rational rank
certificates.

## Classical coverage

| Pair | Common complete levels in the CSV | Classical fortuitous sum over that common interval |
| --- | --- | --- |
| SO(3)/Sp(1) | j=2 through 24 | 1 / 1 |
| SO(5)/Sp(2) | j=2 through 23 | 18 / 18 |
| SO(7)/Sp(3) | j=2 through 23 | 30 / 0 |
| SO(9)/Sp(4) | j=2 through 23 | 3 / 0 |
| SO(11)/Sp(5) | j=2 through 24 | 0 / 0 |

The classical SO(7) fortuitous counts at j=18,19,20,21,22,23 are
1,1,3,5,9,11. Sp(3) has zero through j=23 and one at j=24. SO(9) has
one at j=22 and two at j=23. SO(11)'s one at j=26 occurs in a partial
level: 48/94 sectors, versus 32/94 recorded for Sp(5).

The complete fortuitous-hit lists of each isomorphic pair agree at every
shared recorded level, including their matching partial samples. This does
not turn a partial level into a complete census.

## Published quantum comparison

`data/sdual_SO7_Sp3.txt` covers j=4 through 22. It reports 29 classical
physical-charge mismatches, 16 SO(7) source sectors with nonzero d1 and total
d1 rank 19. Every E2 mismatch count, latest-page mismatch count and failure
count is zero. Nine d3 candidate entries per group are recorded; every saved
rank is zero.

The SO(7) classical fortuitous counts through j=22 sum to 19, equal to the
total d1 rank. The per-level vectors also agree, namely 1,1,3,5,9. This
aggregate equality does not by itself prove that d1 kills precisely the
fortuitous quotient or establish the saturated quantum-product image.

There is a useful additional theorem-level route. If the complete classical
monotone image is spanned by products that have closed all-order quantum
completions, d1 vanishes on that entire image. If its codimension is f and
rank(d1)=f on the complete fixed-level space, then the kernel of d1 equals
the classical monotone image: both have dimension h-f, and the image is
contained in the kernel. Thus E2 is represented entirely by completed
quantum products. Since all those representatives are closed to every
order, all higher differentials vanish on E2, and the quantum-fortuitous
quotient is zero. This implication uses the complete product-generation
and all-order closure premises, in addition to exact f and d1 ranks. The
published tables alone do not establish those premises or promote modular
rank evidence to characteristic-zero certification.

For SO(7) j=18 through 22, the archived f and inferred d1-rank vectors both
equal (1,1,3,5,9). For Sp(3) in this interval both vectors are zero. Under
the stated additional premises this yields quantum-fortuitous count zero
on both sides. For SO(9)/Sp(4), the supplement's j=22 f and d1 ranks are
(1,0) and (1,0), respectively, giving the same conditional conclusion.

`data/sdual_SO9_Sp4.txt` covers only j=4 through 19. All its mismatch and
failure counts are zero. The separate current supplement, the per-charge S-duality section,
documents the extension:

| j | SO(9) classical h | Sp(4) classical h | E2 in each theory | Per-charge E2 mismatches |
| --- | --- | --- | --- | --- |
| 20 | 1304 | 1304 | 1304 | 0 |
| 21 | 1736 | 1736 | 1736 | 0 |
| 22 | 3279 | 3277 | 3277 | 0 |

The supplement reports no d2 candidate pairs and zero d3 ranks through
j=22 for these comparisons. These are published claims, not independently
reconstructed cochain ranks in this audit. Its table extension is not
silently spliced into the machine text file.

## Interpretation constraints

1. `h_computed` omits stable-range sectors. It is a full per-level sum only
   when the level is complete and `stable_range_sectors == 0`. For example,
   the CSV's SO(7) j=18 value is 385; the separate full S-duality sum is 497.
   Comparing 385 with Sp(3)'s 495 would manufacture a false discrepancy.
2. `f` is a classical covering-relative dimension. It is not the dimension
   of the quotient by the localized quantum-product image.
3. The calculation uses highest-weight cochains. These sums count symmetry
   multiplets once, without multiplying by all SU(3) and SU(2) dimensions.
4. The text files expose mismatch counters, not the complete per-charge
   vectors, differential matrices or protected-product matrices.
5. Neither text file supplies a saturated quantum-product rank. By themselves
   they cannot settle the quantum-fortuitous count; the exhaustion argument
   above additionally uses the protected-product theorem and complete inputs.
6. A dash in a higher-differential column is retained as absent reporting;
   the parser does not promote it into an independently proved empty
   candidate set.

## Immutable sources

- [Classical census CSV](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c29c78dfa0dcb580f7572b0162c7ca2e2578fb83/data/N4_SO_Sp_levels.csv)
- [SO(7)/Sp(3) S-duality text](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c29c78dfa0dcb580f7572b0162c7ca2e2578fb83/data/sdual_SO7_Sp3.txt)
- [SO(9)/Sp(4) S-duality text](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c29c78dfa0dcb580f7572b0162c7ca2e2578fb83/data/sdual_SO9_Sp4.txt)
- [Supplement: highest-weight conventions and SO/Sp comparison](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c29c78dfa0dcb580f7572b0162c7ca2e2578fb83/supplement/supplement.tex)
