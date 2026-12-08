# All 10,007 native predecessors of the level-36 middle differential

The selected $F_4$ predecessor has two summands distinguished by jet content. The third-jet summand has dimension 904. The summand containing two odd second jets has dimension 9103 and the following rational basis. The first-jet shape labels the flavour representation of the ten first jets. Colour symmetry refers to exchanging the two marked adjoint arguments. [Independent character inventory](../f4_third_jet_injection_20261205/SOURCE_TYPES.md)

| First-jet shape | Colour symmetry | Ordered traces | Albert contractions | Dimension | Colour minor modulo 1009 |
|---|---|---:|---:|---:|---:|
| $(4,3,2,1)$ | symmetric | 2112 | 344 | 2456 | 594 |
| $(3,3,3,1)$ | symmetric | 561 | 95 | 656 | 293 |
| $(3,3,2,2)$ | symmetric | 613 | 101 | 714 | 494 |
| $(4,3,3)$ | symmetric | 513 | 91 | 604 | 959 |
| $(4,3,2,1)$ | alternating | 2074 | 343 | 2417 | 320 |
| $(4,2,2,2)$ | alternating | 744 | 114 | 858 | 537 |
| $(4,4,2)$ | alternating | 636 | 113 | 749 | 601 |
| $(3,3,3,1)$ | alternating | 554 | 95 | 649 | 271 |

At each original integral first-jet quadruple the evaluation fixes one native test direction for one marked colour and retains all 52 coordinates of the other. The independent reconstruction multiplies ordered trace words without using cyclic or reversal reduction. It rebuilds each graph from its original cubic tensors and inverse metric. The two constructions agree on all 18,725,772 entries. Each displayed colour minor saturates its character dimension. [Native packets and receipts](data) · [Independent evaluator](verify_two.py)

## The common original-coordinate minor

Write the first jets as $X_i$ and the second jets as $Y_{ij}$ for $0\le i<j\le3$. Extract the coefficient of two ordered independent odd parameters after substituting their two test directions into the $Y_{ij}$. This gives twice the bilinear coefficient. Adding its colour-exchanged evaluation with the prescribed sign doubles the selected colour symmetry and cancels the other one.

For each colour symmetry, order the highest weights by dominance. At its leading pair of marked flavours, each family has one term with the original highest first-jet columns. Each later family vanishes on all earlier leading pairs. The diagonal blocks have the eight colour minors above multiplied rowwise by four times their integral leading coefficients. In table order these row factors are $60,4,4,72,12,8,160,4$. Thus the common exterior minor is

$$
\begin{aligned}
 &60^{2456}4^{656}4^{714}72^{604}12^{2417}8^{858}160^{749}4^{649}\\
 &\qquad{}\cdot594\cdot293\cdot494\cdot959\cdot320\cdot537\cdot601\cdot271
 =875\pmod{1009}.
\end{aligned}
$$

Setting the third jets or the two second-jet directions to zero distinguishes the two predecessor summands. The independent third-jet minor is 794. The full predecessor minor is therefore $794\cdot875=558\pmod{1009}$, of order $904+9103=10007$. All native denominators are invertible at this prime. [Joint frame and pivots](data/joint.json) · [Triangularity and determinant verifier](exterior_frame.py) · [Third-jet basis](../f4_third_jet_injection_20261205/BASIS.md)

## The classical action on the exterior summand

For every oriented pair, $Q_0Y_{ij}=[X_i,X_j]$ and $Q_0 X_i=0$. In a monomial with two ordered odd marks, differentiating the second mark contributes a minus sign. Exchanging the two full slots in its flavour-colour coefficient contributes another minus sign. The two terms therefore agree. The coefficient of a residual test direction equals the original two-parameter evaluation with the first direction set to the six native commutators. A second application of $Q_0$ inserts that same direction twice into an alternating bilinear form and gives zero. On a third jet $Q_0^2=0$ is the ordinary Jacobi identity. [Rational action at arbitrary native coordinates](native_two.py) · [Third-jet Jacobi check](../f4_third_jet_injection_20261205/jacobi.py)

At the integral assignment in the action packet the last symmetric row of shape $(4,3,2,1)$ has source value $-1556597060/3$ and image value $1869624680$. Across the eight families there are 9103 rational source values and 9103 rational image values. A separate calculation inserts the six adjoint commutators directly into the two-marked tensors and checks each value modulo 1009. [Exact values](data/exterior-action.json.gz) · [Independent reductions](data/exterior-action.json) · [Replay](check_exterior_action.py)

The predecessor dimension and the rank of its differential are distinct quantities. The [determinant-flavour intersection](OVERLAP.md) determines a rank of 1435 on two of the nine summands. The full rank also involves the other seven.

## Reproduction

From this directory, with NumPy, SciPy and python-flint installed, run

```sh
python -B exterior_frame.py
python -B verify_exterior_action.py
scratch=$(mktemp -d)
for name in 4321-sym 3331-sym 3322-sym 433-sym 4321-alt 4222-alt 442-alt 3331-alt
do
    for kind in traces graphs
    do
        python -B verify_two.py --packet "data/$name.json.gz" --kind "$kind" \
            --checkpoint "$scratch/source-$name-$kind.json"
        python -B exterior_action.py --packet "data/$name.json.gz" --kind "$kind" \
            --checkpoint "$scratch/exact-two-$name-$kind.json"
        python -B check_exterior_action.py --packet "data/$name.json.gz" --kind "$kind" \
            --checkpoint "$scratch/check-two-$name-$kind.json"
    done
done
python -B verify_exterior_action.py --replays "$scratch"
```
