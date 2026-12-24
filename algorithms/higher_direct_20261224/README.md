# Delayed lifts requiring the direct higher action

[Prospective test](TEST.md) · [Transferred powers](PLANES.md) · [Direct action and nilpotence](DIRECT.md)

In the relative ordered complex of four-dimensional $\mathcal N=4$ SYM, two properties hold together for these $SO(N)$ products. The displayed differential $d_r$ is nonzero modulo **every earlier image**. For these leading representatives, omitting the direct action $Q_r$ spoils classical closure for **every solution of the earlier equations**.

Write $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$ in the defining trace and $D=L_3L_2(\operatorname{Tr}_N(x_1^2)/2)$ for the twice-translated scalar quadratic. The $L_i$ insert flavour $i$. Use the leading polynomial $U=D^{r+1}V$ with the one-second-jet cycle $V$ from [the finite identities](PLANES.md). The table uses flavour counts first, then the two dotted counts and the length as subscript. In the last column extract $t_c^{r+3} f_c^{r+1}$ on one free plane, with $t_c,f_c$ the first scalar and field-strength coordinates there. The remaining $S$ uses the retained defining block.

| Group | Level | Page | Source | Target | Extracted image |
|---|---:|---:|---|---|---|
| $SO(13)$ | 72 | 3 | $(13,7,7;3,3)_{24}$ | $(10,4,4;6,6)_{22}$ | $4[S^6]$ |
| $SO(19)$ | 104 | 4 | $(16,9,9;6,6)_{35}$ | $(12,5,5;10,10)_{32}$ | $8[S^{10}]$ |
| $SO(19)$ | 106 | 5 | $(19,11,11;4,4)_{36}$ | $(14,6,6;9,9)_{32}$ | $16[S^9]$ |
| $SO(21)$ | 128 | 7 | $(25,15,15;3,3)_{44}$ | $(18,8,8;10,10)_{38}$ | $64[S^{10}]$ |
| $SO(27)$ | 162 | 9 | $(31,19,19;4,4)_{56}$ | $(22,10,10;13,13)_{48}$ | $256[S^{13}]$ |
| $SO(28)$ | 168 | 9 | $(31,19,19;5,5)_{58}$ | $(22,10,10;14,14)_{50}$ | $256[S^{14}]$ |

## Reconstructing the source

For the six rows respectively use the following coefficients in [equation (1)](PLANES.md#the-same-elimination-in-every-larger-dimension) with $k=1$. Order the rows by increasing grade, then increasing number of marked paths. Use only unmarked rows except at orders four and five, where all allowed marked rows are included. For the unmarked rows keep just the unmarked columns.

| Retained block and power | First incoming order | Coefficients |
|---|---|---|
| $SO(11),6$ | [third](../orthogonal_mixed_20261220/README.md#five-pure-first-hits) | $3/2,-1/4$ |
| $SO(17),10$ | [fourth](../so_d4_20261220/PROOF.md) | $-1/2,-3,0,0,0,3$ |
| $SO(17),9$ | [fifth](../power_rule_20261220/MARKED.md) | $61,-27,0,0,3,0$ |
| $SO(19),10$ | [seventh](../orthogonal_descent_20261219/LOWER.md) | $427/2,-553/4,119/4,-17/8$ |
| $SO(25),13$ | [ninth](../orthogonal_descent_20261219/NINTH.md) | $50521,-47570,16795,-2635,155$ |
| $SO(26),14$ | [ninth](../orthogonal_descent_20261219/NINTH.md) | $691/2,-916/3,1217/12,-15,5/6$ |

The [plane argument](PLANES.md#unbounded-orders-without-a-minimality-assumption-on-1) proves the two properties together at **unbounded orders**. For every integer $a\ge3$ it realizes an order between $a$ and $2a-1$ at level at most $32a+12$. It does not assume that the first successful marked minor always gives the first incoming order.

## The registered products

The [two original predictions](TEST.md) also hold without adding scalar slots. Let $V$ be the [unit third source](../orthogonal_mixed_20261220/README.md#five-pure-first-hits) in thirteen colours or the [weighted fifth source](../power_rule_20261220/MARKED.md#full-columns-and-the-native-primitive) in twenty-one. Marked multiplication lifts the chain with leading term $D^{r+1}V$ through order $r-1$. Its induced image is respectively
$$
 \begin{array}{c|c|c}
 j&\text{source}\longrightarrow\text{target}& d_r[D^{r+1}V]\\\hline
 74&(11,7,7;4,4)_{24}\longrightarrow(8,4,4;7,7)_{22}
     &4320[D^4 S^7]\\
 120&(17,11,11;7,7)_{40}\longrightarrow(12,6,6;12,12)_{36}
     &-\tfrac14[D^6 S^{12}]
 \end{array}
$$
Keep also the two first free ghost jets $\lambda_\pm^c$. In this coefficient $S$ splits as $S_0+2\lambda_+^c\lambda_-^c$ with $S_0$ on the smaller block. Extract $(t_c f_c)^{r+1}\lambda_+^c\lambda_-^c$. The two images become
$$
 4320\cdot2^4\cdot14[S_0^6]=967680[S_0^6],\qquad
 -\tfrac14\cdot2^6\cdot24[S_0^{11}]=-384[S_0^{11}].
$$
These powers first receive orders three at $SO(11)$ and five at $SO(19)$ by the same earlier-image theorems. The coefficient maps therefore detect both images. This also works whenever the original and reduced pure powers have the same first order, including $N-p-2=4$ at third order and $N-p-2=7,\ 2p-N\ge3$ at fifth order.

## What the direct coefficient measures

On $r+1$ copies of the field-strength term of $D$, the extreme divided jets give the coefficient $(-1)^{r+1}4^r$ times the iterated colour bracket in [the defining trace](DIRECT.md#the-extreme-two-outputs). This is a term in the closure test. The page coefficients above belong to the **sum** of the direct and iterated terms. The original undressed terminal chains use only $Q_0,Q_1$. Adding arbitrary leading classical boundaries need not preserve the separate direct-term property. These products do not establish new primitive generators. All orders refer to the [filtered supercharge with the stated hypotheses](../so_d4_20261220/PROOF.md#terminal-complex). There is no untwisted energy or nonperturbative identification here.

## Replay

In this directory of a full checkout use Python 3.13 and NumPy for the upstream colour routines.

~~~sh
python3 -B -S planes.py
python3 -B direct.py
~~~

[planes.py](planes.py) checks the polynomial determinant identity by monomial differentiation, reconstructs the original rows by rational elimination, then replays all transferred coefficients by convolution. [direct.py](direct.py) contracts the two orthogonal completeness terms per edge, compares the native orders one and two, integrates each carried derivative in the original variables and expands the successive operations on noncommuting words. The proofs of the retained earlier-image bounds are the linked block calculations.
