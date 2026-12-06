# A complete classical Ward equation for two first-order targets

At dotted degrees $(1,1)$ and flavour degrees $(6,3,3)$ in the charge-conjugation-odd $SU(3)$ complex, the ten-letter target profiles 1 and 3 have cochain dimensions 181 and 623. A pair of cochains in these spaces is the projection of $Q_0y$ for a common nine-letter first correction $y$ **if and only if** its classical derivative vanishes in one eleven-letter profile. This statement allows arbitrary cochains in both target spaces. [Native pair solve](data/compatibility/pair-native-review.json) · [Successor calculation](pair_ward.py)

A species $(s,d)$ means $s$ theta slots and total dotted Taylor degree $d$ on one letter. The table gives the multiplicities used by the native projector.

| Profile | $(0,1)$ | $(1,0)$ | $(1,1)$ | $(2,0)$ | $(3,1)$ |
|---|---:|---:|---:|---:|---:|
| First target 1 | 0 | 8 | 1 | 0 | 1 |
| First target 3 | 1 | 7 | 0 | 1 | 1 |
| Eleven-letter successor | 1 | 9 | 0 | 0 | 1 |

Enumerating all native letter splits at the fixed weight gives exactly these two parents for the successor. Thus $Q_0^2=0$ makes the projection of $Q_0y$ to the two parents land in the kernel of their sum of outgoing derivatives. The dotted and flavour Weyl alternations give the successor dimension

$$
2322-1612-956+374+368-210-1161+806+478-187-184+105=143 .
$$

Projecting arbitrarily selected native trace words in target 3 and applying the outgoing derivative gives an order-143 minor. The same ordered integer-frame minor has residues 470131 modulo 1000033 and 334807 modulo 1000003. At the first prime, projection after literal trace differentiation and projection before matrix differentiation agree in all $192\cdot160=30720$ coordinates. The outgoing rank is therefore 143 over $\mathbb Q$. [Ordered minors and character terms](data/compatibility/ward.json)

The two targets receive contributions from the same 1852 incident source variables. Their joint incoming rank has a minor of order 661 with residue 603051 modulo 1000033. Hence

$$
661+143=181+623,\qquad 1852-661=1191 .
$$

Rank–nullity proves that the kernel at the two targets is exactly the joint incoming image. Every compatible target pair has 1191 freely prescribable incident coefficients. Direct substitution of a solution prescribing all 1191 free values checks all 873 original evaluation coordinates. [Pair chart dimensions](data/compatibility/pair-result.json) · [Native determinant and substitutions](data/compatibility/pair-native-review.json)

## The 133 shared conditions

The individual incoming ranks are 181 and 613. Their locally soluble pairs have dimension $181+613=794$, of which $794-661=133$ are independent compatibility conditions. On the projected incoming rows of target 1 alone the same successor map has an order-133 minor with residues 735535 and 867600 at the two primes. Each of the 181 tested paths through target 1 cancels the path through target 3 as a signed trace polynomial before finite-colour evaluation. The independently computed joint image has dimension 661. Thus this successor gives all 133 conditions on pairs that are already locally soluble. [Native Ward replay](pair_ward.py)

Adding first targets 0, 5, 8 and second targets 2, 4, 13, 17, 18, 30, 31, 35, 36 gives fourteen equations. The individual ranks sum to 3392. The joint rank is 3259, with native determinant 976861 modulo 1000033. The same $3392-3259=133$ conditions exhaust all dependencies between these fourteen local images. The solver has 14198 free coordinates among 17457 incident variables. Each of the remaining 60182 variables is unrestricted by these fourteen equations. An independent calculation withheld and recovered the 3259 pivot coefficients of the production vector and substituted a rational solution with all 17457 incident coefficients nonzero on 3935 evaluations from 55 matrices. [Joint dimensions](data/compatibility/joint-result.json) · [Original-coordinate tests](data/compatibility/native-review.json)

The stored primitive integer covectors use local coefficients in the native pivot-row bases. Each has a distinguished nonzero coordinate on which the other 132 vanish. Every covector is supported on targets 1 and 3. Their summed pairings vanish exactly on all $1852\cdot133=246316$ incident source-coordinate tests. A separate calculation evaluates each side against the unreduced native matrices modulo 1000033. [Covectors](data/compatibility/covectors.json.gz) · [Independent arithmetic](check_compatibility.py) · [Receipt](data/compatibility/dual-review.json)

## Reproduction

Build the local actions and solutions as in [the original projection calculation](PROJECTIONS.md#reproduction). Use first targets 0, 1, 3, 5, 8 followed by the nine second targets in the order above. With those solution directories supplied in that order as `charts`, run

~~~sh
python -B shared_targets.py --charts "${charts[@]}" --folder "$joint" build
python -B check_shared_targets.py --charts "${charts[@]}" --folder "$joint" \
    --package "$package" --reference "$reference" --archive "$archive" \
    --actions "$actions" --rhs "$rhs" --write "$scratch/native-review.json"
python -B compatibility.py --charts "${charts[@]}" --folder "$joint" --out "$scratch/covectors.json.gz"
python -B check_compatibility.py --charts "${charts[@]}" --package "$package" \
    --reference "$reference" --actions "$actions" --native-review "$scratch/native-review.json" \
    --payload "$scratch/covectors.json.gz"
python -B pair_ward.py --repository "$baseline" --write "$scratch/ward.json"
~~~
