# A second correction that needs the three-input kernel

For each $SU(N)$ with $N\ge3$, the following nonzero classical class admits an exact perturbative representative. Omitting the direct kernel at the second step would give an inconsistent equation **for every first correction**. The induced second differential of this class is zero.

Use the native divided jet $\Psi_{a,b,S}$, with dotted derivative counts $a,b$ and the ordered subset $S$ of the three flavours, numbered from one in the formulas and zero in the code. Write $\phi^i=\Psi_{0,0,\{i\}}$. The source is
$$
O_0=
\operatorname{Tr}(\phi^1\Psi_{0,0,\{1,2\}})
\operatorname{Tr}(\phi^2\Psi_{0,0,\{2,3\}})
\operatorname{Tr}(\phi^3\Psi_{0,0,\{1,3\}}).
$$

The three factors are odd and their order matters. Their classical variations are traces of a scalar times its commutator with another scalar, hence zero. On the Cartan, set each scalar to $\operatorname{diag}(1,-1,0,\ldots,0)$ and the three two-flavour letters to the same matrix times three distinct exterior generators in the displayed order. The top coefficient is $2^3=8$. Every classical boundary vanishes on this substitution. A positive-order incoming map would require a negative initial dotted degree.

## Direct action

Only the three two-flavour letters can supply the six consumed flavour slots. In the displayed order the coefficient of their three exterior monomials in the two successive edge differences is $-1$ with the native odd-field ordering. Permuting the paths changes this sign by the sign of the permutation, cancelled when rearranging the three odd inputs. The two-loop coefficient $-1/6$ and the reversal weight $1/2$ give $1/12$. For each of the six permutations $\sigma$ of the three scalar labels the term is

$$
\frac1{12}\sum_{\substack{0\le k\le2\\\mathrm{dotted\ determinant}}}
(-1)^k\binom2k ((2-k)!k!)^2
\operatorname{Tr}\left(
[[[\Psi_{2-k,k,\varnothing},\phi^{\sigma(1)}],\phi^{\sigma(2)}],\phi^{\sigma(3)}]
\Psi_{k,2-k,\varnothing}\right).
$$

The sum expands the square of the antisymmetric dotted derivative. Its three weights before division by 12 are $4,-2,4$. Summing the six paths gives exactly the 36 cyclic terms of $Q_2O_0$. The [ordered integral](WARD.md) derives this coefficient and the reverse Taylor identities for arbitrary input derivative orders.

For a direct finite-colour test, $E_{ij}$ is the matrix unit in row $i$, column $j$. Each row below specifies the three scalar matrices in order, then the nonzero odd jets. The exterior generators $\xi_1,\xi_2,\xi_3$ anticommute. All other fields are zero. The last column is the coefficient of their ordered product using just the generators in the row.

| Expression | Scalars | Odd jets | Coefficient |
|---|---|---|---:|
| $Q_2O_0$ | $E_{12},E_{23},E_{12}$ | $\Psi_{0,2,\varnothing}=\xi_1 E_{21}$, $\Psi_{2,0,\varnothing}=\xi_2 E_{31}$ | $-4$ |
| $Q_0Q_2O_0$ | $E_{12},E_{13},E_{21}$ | $\Psi_{0,1,\varnothing}=\xi_1E_{21}+\xi_2E_{12}$, $\Psi_{2,0,\varnothing}=\xi_3 E_{31}$ | $-14/3$ |

In particular if $Q_0O_1=-Q_1O_0$, then
$$
Q_0 Q_1 O_1=-Q_1 Q_0 O_1=Q_1^2 O_0=-Q_0 Q_2 O_0\ne0 .
$$
Changing $O_1$ by any $Q_0$-cycle preserves this identity. The term $Q_1 O_1$ alone cannot equal a classical boundary.

## Corrected action

The [rational packet](chain.json) gives $O_0,O_1,O_2,O_3$ at $N=3$, and both terms of the second residual separately. Each entry is a coefficient followed by its list of traces, in order. For general $N$ multiply only the fourth list, $O_3$, by $N/3$. No coupling or kernel is rescaled.

| Order | Dotted-first correction weight | Length | Correction terms | Identity with cyclic support sizes in order |
|---:|---|---:|---:|---|
| 0 | $(0,0,3,3,3)$ | 6 | 1 | $Q_0 O_0=0$ |
| 1 | $(1,1,2,2,2)$ | 5 | 18 | $Q_1 O_0+Q_0 O_1=0$ with $54,54$ |
| 2 | $(2,2,1,1,1)$ | 4 | 284 | $Q_2 O_0+Q_1 O_1+Q_0 O_2=0$ with $36,456,492$ |
| 3 | $(3,3,0,0,0)$ | 3 | 6 | $Q_1 O_2+Q_0 O_3=0$ with $16,16$ |

To obtain $O_1$, cycle the three odd factors, solve the classical equation on the first two and append the third. Each cyclic permutation is even. The first kernel within one factor vanishes since one flavour is missing. Thus every cross term occurs once. The next two linear systems use one trace each. The solver needs one primitive since the full equations are checked as polynomial identities. For any other first correction $O_1+H$ with $Q_0H=0$, its residual differs by $Q_1H$. Hence
$$
d_2[O_0]=[Q_2O_0+Q_1O_1]=[-Q_0O_2]=0
\quad\text{modulo }\operatorname{im}Q_0+Q_1\ker Q_0 .
$$

All equalities hold in the cyclic trace algebra before imposing any extra finite-rank relations. Each first-order reconnection can create at most one empty trace and each second-order reconnection at most two. The central summand of the defining completeness relation cancels in every commutator. All coefficients are therefore polynomials of degree at most two in $N$, including the prescribed linear $O_3$. Equality in the free cyclic basis at $3,4,5$ proves the identities for all $N$. The two matrix-unit tests embed in every such $N$.

The third kernel on $O_0$ needs nine flavour slots on four letters which supply at most seven. $Q_2 O_1$ needs six flavour slots and there are only six in total, but every term has either two or one two-flavour letters and all the others have at most one flavour, giving at most five on a triple. The replay also computes both zero images. Higher equations would need a negative flavour count. Thus the chain ends at $O_3$.

## Verification and scope

The [registration](REGISTRATION.md) covers the search for a positive map. This low-degree example is an algebraic control outside the discovery claim. The [solver](chain.py) uses the original $Q_1,Q_2$ trace operations. The [second implementation](check_chain.py) reads back the packet, recomputes classical splits, expands the nested brackets, evaluates literal exterior matrices and sums both orientations of the ordered fan. The fan and native routines share the two-loop colour contraction library. The nested-bracket and matrix-unit tests avoid this library. The [Ward replay](check_ward.py) separately checks the line operation against both coefficient packets and tests the brackets on unrestricted three-colour coordinates.

The relative complex, native trace convention and formal-to-physical assumptions are those of the [pinned baseline](https://github.com/lbotao399-stack/quantum-lifts-results/tree/1ab48ec1e5bd34b0bbb972916d674199e4464318) and [fan kernel](../pure_jet_orders_20261205/FANS.md). No untwisted energy or instanton is computed. F-E05 remains open.

From this directory in a full checkout run the following with Python 3.13, NumPy, SciPy and python-flint.

~~~sh
python3 -B verify.py
~~~

Exit status 0 reproduces the [hashes, exact counts and checks](receipt.json). The table entries count cyclic terms, without interpreting them as physical degeneracies.
