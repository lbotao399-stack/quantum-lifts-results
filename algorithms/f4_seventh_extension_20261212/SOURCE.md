# Seventh-power source and correction inventory

The [native inventory](https://github.com/lbotao399-stack/quantum-lifts-results/blob/15da754de5c0db94a3d17b5f3c6d97e69915efb5/algorithms/f4_complete_source_20261124/README.md#exact-native-inventories-and-correction-freedom) supplies the following adjacent cochain counts for the two charge vectors. The [character code](https://github.com/lbotao399-stack/quantum-lifts-results/blob/15da754de5c0db94a3d17b5f3c6d97e69915efb5/algorithms/f4_complete_source_20261124/character_inventory.py) uses the Weyl and symmetric-group character inputs pinned in that packet. The counts are independent of the marked Ward solve. Each displayed Taylor type contributes with branching multiplicity one. The table entries are dimensions of cochains, before taking classical homology.

## Second sources

The order-two input has charge $(5,5;2,2,2)$ and length $15$. The total Taylor degree is $5+5+2+2+2=16$. Since a relative letter has degree at least one, every word consists of a single second jet and fourteen first jets. The possibilities are exhausted by the following table. The notation $U,V$ is for dotted first ghosts.

| Second jet | First scalars | First dotted ghosts |
|---|---:|---|
| Matter fermion | 4 | $5U,5V$ |
| Dotted derivative of a scalar | 5 | $4U,5V$ or $5U,4V$ |
| Second ghost jet | 6 | $3U,5V$ or $4U,4V$ or $5U,3V$ |

The [ten physical spin and flavour singlet types](https://github.com/lbotao399-stack/quantum-lifts-results/blob/15da754de5c0db94a3d17b5f3c6d97e69915efb5/algorithms/f4_complete_source_20261124/second_source_inventory.json) have the following complete dimensions.

| Taylor type | Length 14 | Length 15 | Length 16 |
|---|---:|---:|---:|
| $(7,7,1,1)$ | 56424 | 13839 | 1729 |
| $(7,6,2,1)$ | 347116 | 85946 | 9647 |
| $(7,5,3,1)$ | 650606 | 166396 | 19376 |
| $(8,7,1)$ | 36620 | 8197 | 854 |
| $(6,6,2,2)$ | 220173 | 58673 | 7410 |
| $(6,5,3,2)$ | 698612 | 189196 | 22954 |
| $(8,6,2)$ | 128865 | 30010 | 3245 |
| $(5,5,3,3)$ | 217297 | 62866 | 8553 |
| $(8,5,3)$ | 199864 | 47540 | 5193 |
| $(8,8)$ | 2980 | 737 | 140 |
| **Total** | **2558557** | **663400** | **79101** |

The full Taylor Ward identity singles out $(5,5,3,3)$. The dual proof covers the entire middle column, so it needs no additional exclusion by Taylor symmetry. For each of its cochains, $Q_0$ splits only the second jet. Its possible images are precisely the scalar, differentiated-scalar and pure-ghost bracket images tested by the Ward functional. A classical cycle is a linear combination with zero **sum** of these images. Requiring each summand to vanish separately would miss mixed cycles. The single functional constructed by the rank argument evaluates the sum.

## First corrections

The first correction has charge $(6,6;1,1,1)$ and length $14$. Again $6+6+1+1+1=15$ leaves a single second jet. The corresponding counts of first scalars and total first ghosts are $(1,12)$, $(2,11)$ and $(3,10)$ for the three rows in the same order as above.

The [four correction types](https://github.com/lbotao399-stack/quantum-lifts-results/blob/15da754de5c0db94a3d17b5f3c6d97e69915efb5/algorithms/f4_complete_source_20261124/first_correction_inventory.json) have the following dimensions. The prior rank certificate gives rank $2959$ onto the entire length-15 space. Since $Q_0$ preserves the Taylor decomposition, each component is onto. Its kernel is obtained by subtraction in each row.

| Taylor type | Length 13 | Length 14 | Length 15 | Kernel at length 14 |
|---|---:|---:|---:|---:|
| $(8,6,1)$ | 20091 | 4858 | 573 | 4285 |
| $(7,6,2)$ | 38919 | 9924 | 1167 | 8757 |
| $(6,6,3)$ | 30171 | 8203 | 1107 | 7096 |
| $(9,6)$ | 3987 | 910 | 112 | 798 |
| **Total** | **93168** | **23895** | **2959** | **20936** |

For the target $S^7$ all nonsinglet components drop out after invariant projection. Every cycle at the source has a correction, and adding **any** of these $20936$ homogeneous directions changes the evaluation by $\lambda Q_1 Z=\eta Q_0 Z=0$. This proves the map vanishes on the entire admissible source quotient as soon as the [extension identity](README.md#the-ranks-that-decide-the-question) holds. There is no assumption on the rank of the incoming classical boundary map, or on a presentation of its quotient.

From the [earlier inventory directory](https://github.com/lbotao399-stack/quantum-lifts-results/blob/15da754de5c0db94a3d17b5f3c6d97e69915efb5/algorithms/f4_complete_source_20261124/README.md), regenerate the two numerical tables with the following commands.

```sh
python3 -B character_inventory.py --out /tmp/f4-second-source.json
python3 -B character_inventory.py --order 1 --out /tmp/f4-first-corrections.json
```

## The complete classical cycle space

There is also an exact count of the source cycles before quotienting. Length 16 consists entirely of first jets. At that length the annihilator of all classical images is precisely the subspace of $H$ satisfying $k=0$ and $D=0$. The [rank comparison](README.md#the-ranks-that-decide-the-question) gives its dimension $5-3=2$. Consequently the successive contributions to the image dimension are
$$
\begin{aligned}
 \text{pure ghosts}&\quad 79101-239=78862,\\
 \text{matter after pure ghosts}&\quad 239-87=152,\\
 \text{differentiated scalars after both}&\quad 87-2=85.
\end{aligned}
$$
Thus, on the full physical singlets,
$$
 \operatorname{rank}(Q_0\colon 15\to16)=78862+152+85=79099,\qquad
 \dim\ker(Q_0\colon15\to16)=663400-79099=584301.
$$
Here the integers 15 and 16 label lengths. Projection of the space of pairs $(X,X_1)$ with $Q_0X=0$ and $Q_0X_1=-Q_1X$ onto $X$ is onto. Its kernel has dimension $20936$, so the total dimension of the space of pairs is $584301+20936=605237$. The zero pairing holds on all these pairs. This count does not assign that dimension to the cohomology of the source.

At length 16 the two-dimensional quotient **is** the classical cohomology, since there is no length 17 at total Taylor degree 16. It restricts to zero on the Cartan. Each terminal word contains five first ghosts of one dotted species, and the fifth exterior power of the four-dimensional Cartan is zero. This observation makes no claim about primitivity or survival of these two terminal classes.

## The actual second-page quotient

Take the physical singlets throughout. At the charges $(5,5;2,2,2)$ every classical cycle is first-page closed because the first-correction map at $(6,6;1,1,1)$ is onto the entire length-15 space. Thus the second-page source is precisely
$$
\frac{
 \ker\big(Q_0\text{ at }(5,5;2,2,2)\text{ on length }15\big)
}{
 \begin{gathered}
 Q_0\big(\text{all length-14 cochains at }(5,5;2,2,2)\big)\\
 {}+Q_1\big(\ker(Q_0\text{ at }(4,4;3,3,3)\text{ on length }15)\big)
 \end{gathered}
}.
$$
The numerator has dimension $584301$. The first denominator term uses every one of the $2558557$ length-14 cochains. The second term accounts for all incoming first differentials. Indeed $Q_1$ preserves length and shifts charges by $(1,1;-1,-1,-1)$, taking $(4,4;3,3,3)$ to $(5,5;2,2,2)$. The input Taylor degree is $4+4+3+3+3=17$. At length $15$ this gives either one third jet with fourteen first jets or two second jets with thirteen first jets. Both possibilities are included.

On the length-14 domain of the first term and the closed length-15 domain of the second term the extension identity gives
$$
 \begin{aligned}
 \eta Q_1 Q_0&=\widehat h Q_0^2=0,\\
 \left.\eta Q_1^2\right|_{\ker Q_0}
 &=\left.\widehat h Q_0 Q_1\right|_{\ker Q_0}
 =-\left.\widehat h Q_1 Q_0\right|_{\ker Q_0}=0.
 \end{aligned}
$$
Both images are therefore annihilated separately. The argument on the whole numerator proves the zero map on this quotient without requiring a dimension for the quotient or assuming that the two denominator terms are disjoint.
