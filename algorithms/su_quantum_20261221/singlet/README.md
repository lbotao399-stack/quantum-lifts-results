# A primitive $SU(3)$ singlet becomes a quantum product

[Selection](../RELATIONS.md) · [Dotted kernel](DOTTED.md) · [Witness at 251](witness-251.json.gz) · [Witness at 239](witness-239.json.gz) · [Receipt](receipt.txt)

At level 36 and $C=+1$ combine protected products of a quadratic with a length-eight parent, with the quadratic first. The leading relation has ten letters. Subtract its full quantum boundary and divide by $\hbar$. The leading term now has nine letters and is nonzero on the single classical cohomology line of diagram BBBBBBB. The [negative-sign first differential](../../su3_d1_20261221/README.md) acts on neither space.

## Classical relation

Use [the signed rational ranks](../../su3_window_20261221/level36/RANKS.md). A diagram letter is its row length, starting at A for one. The two incident ranks are those of $Q_0$ on the preceding and indicated lengths.

| Diagram | Length | Cochains | Incoming | Outgoing | Cohomology | Stable |
|---|---:|---:|---:|---:|---:|---:|
| CCCBB | 8 | 4,238 | 2,051 | 2,172 | 15 | 15 |
| CCCBBB | 9 | 37,060 | 19,214 | 17,846 | 0 | 0 |
| CCCBBB | 10 | 27,710 | 17,846 | 9,858 | 6 | 6 |
| BBBBBB | 7 | 428 | 201 | 227 | 0 | 0 |
| BBBBBBB | 9 | 1,481 | 958 | 522 | 1 | 0 |

Take the fifteen representatives $X$ in [products.cpp](products.cpp). Multiply by the invariant quadratic along the horizontal strip CCCBB to CCCBBB. This means applying the classical Pieri inclusion to the **input components** of the two protected factors, then taking this same linear combination of their marked products at every order. The entire classical product lies in CCCBBB. At higher order the output need not. Its leading compact weight has two dotted counts and three flavour degrees $(3,3;3,3,3)$.

Write $P$ for the 15 ordinary product columns, $E$ for a basis of their nine relations in cohomology and $K$ for the corresponding nine boundary primitives in the [colour coordinates](../../su3_d1_20261221/COMPONENTS.md#colour-and-order). The classical split in the program is $Q_0/\mu$ where $\mu$ is its common colour factor. At either prime,
$$
\operatorname{rank}[Q_0\mid P]=17852,\qquad
\operatorname{rank}E=9,\qquad
P E=(Q_0/\mu)K.
$$
The source cycles lift with the prescribed residues because the outgoing rank 2,172 is exact on its unit minor. Their independence modulo the incoming rank 2,051 makes them a full basis. They therefore come from protected products, up to a classical boundary. Subtract the full quantum boundary with that leading primitive to use the chosen cycles. The rank bound $17846+6$ and the attained augmented minor then lift $E$ and $K$ over the local ring. At length nine the ambiguity in $K$ is exact.

Let $P_0=P E$ and $P_1$ be the first two coefficients of this combination of completed products. The full difference with $\mathbf Q(K/\mu)$ vanishes at order zero. Thus
$$
Q_0\big(P_1-Q_1K/\mu\big)=0,\qquad
(3,3;3,3,3)\longrightarrow(4,4;2,2,2).
$$
It suffices to pair the BBBBBBB projection of this cycle. No projection is imposed on the allowed quantum corrections.

## Bounding every marked term

The first correction of the quadratic would have one adjoint letter and vanishes by gauge invariance. For the parent correction the classical multiplication ending in BBBBBBB must start at BBBBBB, the only diagram obtained by removing a horizontal pair. Keep **all 428 cochains** at length seven. Their multiplication matrix is `T`. Any change by a closed cochain at this diagram and length is a boundary, since $428-201-227=0$.

Use the [one-loop marked product, equation (2.34)](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L3186-L3211). Its second derivative acts on the *uncontracted* letter of the first factor. Only one old parent letter participates. The remaining seven letters are untouched. If the old letter has $i$ Taylor slots, the two replacements together have $i+1$. Their colour intertwiner is the ordinary bracket split, since contracting one quadratic index with the cubic vertex leaves the invariant bracket tensor.

The spectator diagram must fit inside BBBBBBB and be obtained by removing a vertical $i$-strip from CCCBB. The first three rows must each lose a box, so $3\le i\le5$. The spectator is $(2^{8-i},1^{i-3})$. The two outputs must fill both initially empty rows, hence each has at least two slots. In increasing sizes the possible intermediate diagrams are exactly

| Old size | New sizes | After the first replacement |
|---:|---:|---|
| 3 | 2, 2 | BBBBBAA |
| 4 | 2, 3 | BBBBAAA |
| 5 | 2, 4 | BBBAAAA |
| 5 | 3, 3 | BBBBAAA |

Each branching along the listed strips has multiplicity one. The local coefficient is independent of the resolution of the common spectator. [contact.hpp](contact.hpp) moves spectators to the front, applies that bracket split on the exposed edge, then restores the graded order with the occurrence multiplicity. Allow a separate coefficient for each of the four paths and each of the fifteen parents. The 60 columns `marked` contain the actual term for **any** of its prescribed local weights.

## Reduction of the actual cycle

In the [ordered pair convention](DOTTED.md) remove the common nonzero Taylor coefficient $\alpha$ for contracting the flavour triple and inserting the dotted pair. The adjoint Casimir is $9\lambda$. After extracting $\alpha\lambda/(2\mu)$ the array `image` is the contribution of $Q_1K/\mu$. In these same coordinates the two parts of $P_1$ above have coefficients regular at 251 and 239 modulo boundaries. Here is why.

1. All three paths, acting on the primitive, on the parent or across the product, use one alternating flavour evaluation and one horizontal dot insertion. They act by permutations of the other slots. Resolve the identity just after the evaluation and before the insertion, moving spectator slots past these strips. Any contraction of an inserted dot with the flavour tensor vanishes. Between the projected input CCCBBB and the output BBBBBBB the common diagram must be BBBBBB. This factors out the **same** highest-line coefficient on every path, before reduction. The remaining changes of basis use hook lengths, strip averages and content differences on at most fifteen slots.
2. In the colour coordinates the parent equation $Q_0 X_1=-Q_1X$ contains the same split and pair factors. After extracting them the right side is integral at the two primes. The rank-227 minor solves this equation on BBBBBB with integral coefficients. A different completion differs there by a boundary, which remains a boundary after ordinary multiplication. No integrality of a completion in a different diagram is needed.
3. The marked contraction uses one bracket instead of two brackets followed by an inverse split. Contracting the quadratic metric leaves precisely the split tensor, with the same inverse invariant form as the ordered pair. Equivalently, scaling a bracket scales $Q_1/\mu$ and the marked term once each. In a traceless matrix-unit frame the completeness coefficient is $1/3$ and the adjoint Casimir for the trace form is six. Thus the remaining colour ratio uses only units at these primes. The marked simplex moments are factorial ratios with arguments bounded by the slot count plus two. The common one-loop prefactor cancels in the relative convention. These conclusions hold also for a change of the original invariant pairing.

Consequently the enlarged column span may be tested after reduction. No upper bound on the characteristic-zero rank of the enlarged contact space is being inferred from a modular rank.

## Finite witnesses

Let $U$ concatenate the 2,030 incoming columns, `T` and `marked`. Write $A$ for the outgoing classical matrix in the same coordinates and use `image` for the nine ordered-pair columns. [action.cpp](action.cpp) gives in both fields
$$
\begin{aligned}
\operatorname{rank}U&=1192,&\operatorname{rank}AU&=234,\\
\operatorname{rank}[U\mid\mathrm{image}]&=1193,&
\operatorname{rank}[AU\mid A\,\mathrm{image}]&=234 .
\end{aligned}
$$
Thus $1192-234=958$ with the contact terms, and $1193-234=959$ after the ordered action. [dual.py](dual.py) computes the 289-dimensional left kernel of $U$ separately in FLINT, reversing both orders at 239. It checks a functional against **every** column by integer arithmetic. The rows on `image` are

| Prime | Values in the respective relation basis |
|---:|---|
| 251 | $112,44,231,74,76,160,144,85,30$ |
| 239 | $234,30,114,137,226,188,227,204,213$ |

The first pairing of the reduced difference at 251 is $-112\ne0$. The functional acts on reduced coordinates. Its value depends on the chosen column and dual. If the rational cycle were a boundary, the rank-958 unit minor would give an integral boundary solution and the pairing would vanish. It therefore generates the one-dimensional line. At positive $C$ every classical class in the window survives. The divided difference gives an actual Laurent product with this leading component. The [upper bound](../RELATIONS.md) excludes every other gain.

Each compressed JSON file stores the field, the first column of $E$, its product, the first primitive, its ordered image, the functional and its nine values. Indices follow the zero-based arrays built by the two programs. From this directory run `python3 -Bu run.py`. The replay reconstructs every array and compares the decompressed files byte for byte.
