# The four-colour class at level 28

Use the [transposed Taylor conventions and characteristic-zero rank argument](PROOF.md). The multiplicity calculation on $t=(4,2,2,2,2)$ at letter number nine gives
$$
\dim H^9=8638-5308-3321=9,\qquad C=-1 .
$$
The stable and proper-product columns give eight independent classes. Here is an upper bound on their rank that uses no zero test modulo a prime.

## The stable kernel

At length nine consider the map from the free stable trace cohomology to the four-colour cohomology. Let $Z$ be its kernel. It is preserved by the Taylor translations $T$ and lowerings $L$ of [the lowering calculation](PROOF.md#taylor-lowering), since these act on labelled slots and commute with colour specialization. Restrict multiplicities to subdiagrams of $(4,2,2,2,2)$. No diagram of degree below nine can enter and none of these diagrams is a row.

The following subtraction computes the contribution of relations generated in smaller degrees. Take a lowest remaining nonzero degree of $Z$. All lowerings vanish there. From every copy of shape $s$ at this degree, the translation injection gives exactly one copy for each vertical strip appended to $s$, including the empty strip. The injection proof works on the whole lowest-degree space at once. These copies form a subspace preserved by both operations. For $T$ this uses anticommutation, and for $L$ it follows by commuting through the translations. Pass to the quotient and repeat. This argument can be performed on the indicated downward-closed diagram list. A missing diagram cannot translate to a diagram in the list, and in the quotient every lowering of a translated vector reduces to earlier translations by the same anticommutator. Equivalently, for a new lowest class with lowerings in the preceding span, the new relations modulo that span inject by the same induction. No splitting of a general Lie superalgebra representation is needed.

Thus at each proper subdiagram the number of new relations is the free multiplicity less the finite stable rank and less the contributions by nonempty vertical strips from preceding rows of the table. In all these cases the separately verified stable columns span the entire finite cohomology.

| Shape | Free | Finite | Relations already generated | New relations |
|---|---:|---:|---:|---:|
| $(2,2,2,2,1)$ | 0 | 0 | 0 | 0 |
| $(3,2,2,1,1)$ | 0 | 0 | 0 | 0 |
| $(3,2,2,2)$ | 1 | 0 | 0 | 1 |
| $(4,2,1,1,1)$ | 0 | 0 | 0 | 0 |
| $(4,2,2,1)$ | 1 | 0 | 0 | 1 |
| $(2,2,2,2,2)$ | 0 | 0 | 0 | 0 |
| $(3,2,2,2,1)$ | 2 | 0 | 1 | 1 |
| $(4,2,2,1,1)$ | 3 | 1 | 1 | 1 |
| $(4,2,2,2)$ | 3 | 0 | 2 | 1 |
| $(3,2,2,2,2)$ | 1 | 0 | 1 | 0 |
| $(4,2,2,2,1)$ | 10 | 4 | 5 | 1 |

In the target the three contributing new relations originate at $(3,2,2,2,1)$, $(4,2,2,1,1)$ and $(4,2,2,2,1)$. The added boxes lie respectively in rows $1,5$, rows $4,5$ and row $5$. Hence
$$
8\le \dim\operatorname{im}(\text{stable})\le 11-1-1-1=8 .
$$
All proper factors have smaller degree, hence are stable by the full window calculation. The target is a non-hook, so every stable class there is a proper product. This proves that the quotient by all proper products has dimension **one** on this diagram.

## Free multiplicities from two characters

[checks/relations.py](checks/relations.py) computes the entries in two ways. For a connected factor of letter length $m$ and $k$ excess slots the transposed shape is $(m,1^k)$ and the parity is $k\bmod 2$. The first row bound gives $2\le m\le4$. At length nine through twelve slots we need $0\le k\le3$.

First grade by letter length $y$ and excess $e$. Use a variable $u$ for length and $v$ for excess. The logarithm of the free character is
$$
\sum_{\substack{2\le m\le4,\ 0\le k\le3\\\mathrm{connected\ hooks}}}
\sum_{\substack{r\ge1\\\mathrm{cycle\ lengths}}}
\frac{(-1)^{k(r-1)}}r u^{rm}v^{rk}
s_{(m,1^k)}(x_1^r,x_2^r,\ldots),
$$
to the required orders, where $s$ denotes a Schur character. Apply $u\,\partial_u$ and multiply by the free character to obtain its derivative. The recurrence for the coefficient of $u^yv^e$ therefore uses the factor $m(-1)^{k(r-1)}/y$ against the coefficient with indices $y-rm,e-rk$. Expand each Schur character in permutation power sums, and pair with the required diagram by the ordinary permutation character. At the target, only the following types contribute. Pairs denote $(m,k)$.

| Multiset of connected hooks | Multiplicity |
|---|---:|
| $(3,0),(2,0),(2,1),(2,2)$ | 3 |
| $(3,0),(2,1),(2,1),(2,1)$ | 1 |
| $(3,1),(2,0),(2,0),(2,2)$ | 2 |
| $(3,1),(2,0),(2,1),(2,1)$ | 3 |
| $(3,2),(2,0),(2,0),(2,1)$ | 2 |

Second, take five ordinary auxiliary labels. At each weight of a hook the semistandard tableaux have the smallest occupied label in the top left. For support size $b$, choose $k$ of the other $b-1$ labels for the strictly increasing column. The rest of the first row is fixed. Thus the weight occurs with multiplicity $\binom{b-1}k$. For multiplicity $a$ and repeated use $l$ the direct monomial count is $\binom{a+l-1}l$ for even parity and $\binom al$ for odd parity. Multiply over all weights and hooks. Multiply the result by the five-variable Weyl alternant and read the desired highest coefficient. This computation uses neither permutation characters nor the cycle recurrence. The answers agree on all twelve diagrams.

## Charges and quotient witness

At level 28 there are six distinct weights, each with multiplicity one. They are $(2,2;4,2,2)$ and $(2,2;3,3,2)$ with all distinct permutations of the flavour entries. In particular all six are outside the joint span of products and dotted derivatives. Both derivative parents have smaller degree and are stable. The third row has size two, so the Taylor selection rule forbids every outgoing differential. All other classes at this level admit the marked completions specified in [the formal consequence](PROOF.md#perturbative-consequence-within-the-relative-complex), which excludes incoming images.

The `complement` record at this diagram and length in [the diagram packet](data/su4.json.gz) contains the full reduced representative and separating dual, including every signature. [The verifier](classical.py) checks the split, the entire preceding transpose, evaluation one on the representative and zero on all eight product columns. For the rational choice retain the indicated free entries of the representative and solve its pivot equations. Choose the covector in the annihilator of the rational preceding image to vanish on the eight independently lifted products and to take value one on that representative. Those nine evaluation equations on the cohomology dual have a unit determinant at 251. They determine a separating dual over the local ring. This proves closure and nonexactness in characteristic zero.
