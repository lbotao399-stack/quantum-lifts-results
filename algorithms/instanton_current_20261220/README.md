# Charge-one supercharge on the physical R-007 channel

[Registered calculation](REGISTRATION.md) · [Regulated microscopic insertion](INSERTION.md) · [Independent scalar test](DRESSINGS.md) · [Checks](receipt.txt)

In the weak-cusp instanton expansion of the physical $SU(3)$ theory the coefficient of $e^{2\pi i\tau}$ in the supercharge transferred to perturbative cohomology is zero. With the [physical columns and forms](../su3_primary_20261220/RADIAL.md) the two primary matrices, for each of the ten flavour components, are
$$
0_{14\times 1},\qquad 0_{8\times 14}.
$$
The result includes **every power and logarithm of** $g_{\rm YM}$ in that coefficient. It is a zero decision on a nonscalar channel with allowed partners. It gives no example of a nonzero instanton lift. The positive [relative two-loop differential at $G_2$](../g2_d2_20261219/README.md) is a different map.

Use the ordinary physical inputs of [the insertion](INSERTION.md#physical-inputs-and-chirality) and the [perturbative channel](../su3_primary_20261220/WARD.md). The proof concerns the expansion in instanton and anti-instanton factors, ordered after perturbative cohomology. It does not construct the four-dimensional path integral mathematically or require convergence of its weak-coupling series.

## Domain and normalization

Use $Q=Q^4_-$, $Q^\dagger=S^-_4$ and $j=2(E+J_L)=30$, in the convention of [the physical census](../su3_primary_20261220/CHANNEL.md). Here $E$ is the radial energy and $J_L$ the selected left spin component. At dotted spin zero, charge conjugation $-1$, flavour $(3,0)$ and highest $R_i+J_L=(7,4,4)$ the five dotted pair counts $s=0,1,2,3,4$ give
$$
(n_+,n_-;\theta_1,\theta_2,\theta_3)=(s,s;7-s,4-s,4-s),\qquad
Y=15-s-2J_L .
$$
$Y$ is letter count. All five spaces participate. The two ranks in the table are the incident ranks of the leading interacting differential. Its cohomology survives in physical perturbation theory by the linked Ward proof.

| $2J_L$ | Cochains | Incoming | Outgoing | Survivors | Lowest | Stable lowest |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 42,725 | 8,251 | 34,206 | 268 | 1 | 1 |
| 5 | 100,623 | 34,206 | 65,857 | 560 | 14 | 13 |
| 4 | 130,080 | 65,857 | 63,579 | 644 | 8 | 8 |

Take the columns `EBBBB7`, then `FCCB9` followed by `GDD10`, then `EBBBB9` of [radial.json](../su3_primary_20261220/radial.json). The middle form has the indicated direct sum at the free end. Continue the entire frame by the [normal-product and metric transport equations](../su3_primary_20261220/WARD.md#construction-of-the-physical-operators) including off-diagonal mixing. The ten weights obtained by $i,l$ undivided flavour lowerings have form factors $3!\,i!\,l!/(3-i-l)!$ for $i,l\ge0$ and $i+l\le 3$. The full superconformal parents have the additional factors $6,5,4$, respectively. A zero matrix in the stated frames gives zero with these factors included.

## The charge-one equation

Write $Q^{(0)}$ for the full perturbative physical charge. A superscript in parentheses here denotes the power of $e^{2\pi i\tau}$ with zero anti-instanton power. In particular $Q^{(1)}$ is **not** the one-loop jet kernel. Let $A$ and $c$ be the endpoint matrices and current coefficient in the [evaluated insertion](INSERTION.md#evaluating-the-sum). Put all charge spaces together so that a right factor of $A$ acts on the input and a left factor on the output.

Choose the perturbative frame of harmonic states and contractible pairs. It is regular at zero coupling. On the free face the divided charge $(4\pi/g_{\rm YM})Q^{(0)}$ has a gapped nonzero part at zero coupling. The [invariant graph](../su3_primary_20261220/WARD.md#the-finite-mixing-equations) and its orthogonal complement therefore give this split without dividing by any instanton eigenvalue. Outside the free face the free gap suffices. Under a change by a matrix $F$ of basis columns the action and connection are
$$
Q\longmapsto F^{-1}QF,\qquad
A\longmapsto F^{-1}AF+F^{-1}\partial_\tau F .
$$
The perturbative connection still starts at power at least two. There is no orthogonality assumption on $A$.

From $Q^2=0$ the coefficient $Q^{(1)}$ sends perturbative cycles to cycles and boundaries to boundaries. Call its induced matrix $d$ on the perturbative harmonic columns. The unmarked Ward charge is $G^{-1}M$ with output form $G$ and current matrix $M$. In particular its first coefficient uses
$$
Q^{(1)}=(G^{(0)})^{-1}\big(M^{(1)}-G^{(1)}Q^{(0)}\big).
$$
A change of the instanton part of a representative contributes a perturbative boundary on a perturbative cycle. This is the complete first transfer. Using the marked equation gives
$$
\begin{aligned}
(2\pi i+\partial_\tau) Q^{(1)}
={}& Q^{(1)}A^{(0)}-A^{(0)}Q^{(1)}+c^{(0)}Q^{(1)}\\
 &+Q^{(0)}A^{(1)}-A^{(1)}Q^{(0)}+c^{(1)}Q^{(0)} .
\end{aligned}
$$
The derivative inside the parentheses acts on the coefficient. The second line is zero after transfer, including arbitrary charge-one operator mixing and current contact terms. On the first line $A^{(0)}$ preserves both cycles and boundaries. Indeed differentiate $Q^{(0)}v=0$ for a constant cycle coordinate $v$ in the split frame. The zeroth marked equation gives $Q^{(0)}A^{(0)}v=0$. Applying that equation to a boundary $Q^{(0)}u$ shows $A^{(0)}Q^{(0)}u$ is a boundary since the perturbative image is a constant subspace in these coordinates. Thus with $A^{(0)}$ now acting on cohomology,
$$
(2\pi i+\partial_\tau)d
=dA^{(0)}-A^{(0)}d+c^{(0)}d .
$$
At the smallest nonzero power $r$ of $d$, write its coefficient as $P(\log g_{\rm YM})$. The right side and the differentiated coefficient have zero power-$r$ part by the two-unit bound. Hence
$$
2\pi iP=0 .
$$
This excludes every leading power, including negative powers. No entry of a local mixing matrix has been set to zero to obtain the result. Before the lowest-weight restriction the two zero maps have $560\cdot268=150080$ and $644\cdot560=360640$ entries per flavour component. The ranks are zero. The kernels have dimensions $268,560$ and the cokernels $560,644$, respectively. At lowest weight the kernels have dimensions $1,14$ and the cokernels $14,8$. The radial adjoint gives the conjugate statement with the conjugate topological factor. No linear energy test is used.

## Higher positive orders and the two next checks

The same insertion in the full theory gives the marked equation at every order. The following recursion also keeps terms with disconnected instantons. Write $T$ for an even change of frame with $T^{(0)}=1$ and $b$ for a scalar with $b^{(0)}=1$. For this calculation set the anti-instanton variable to zero. Solve
$$
\partial_\tau T=T A-A^{(0)}T,\qquad
\partial_\tau b=(c-c^{(0)})b .
$$
On the full series the derivative includes the topological weight. To compute $T^{(k)}$ apply
$$
X\ \longmapsto\ (2\pi i k+\partial_\tau)X + A^{(0)}X-X A^{(0)}
$$
in reverse to the known right side
$$
\sum_{\substack{1\le l\le k\\\mathrm{instanton\ orders}}}T^{(k-l)}A^{(l)} .
$$
At each Laurent power subtract already known lower powers and divide by $2\pi i k$. For $b$ omit both matrix terms and use $b^{(k-l)}c^{(l)}$ on the right. This works separately for every $k>0$. Differentiation and multiplication with the perturbative connection raise powers by at least two.

Direct differentiation gives
$$
Q=b T^{-1}Q^{(0)}T .
$$
Indeed the right side solves exactly the same marked equation with the same constant part. At a first discrepant instanton order the difference solves the homogeneous equation of the preceding section with $2\pi i$ replaced by $2\pi i k$. The same power test excludes it on the **whole** space. The transformation at each positive order can have coupling poles. It uses no inverse exponential.

Here are explicit charge-two and charge-three checks on a general perturbative cycle $v$. Put $v^{(0)}=v$. The next three corrections, from $T^{-1}v$, are
$$
\begin{aligned}
v^{(1)}&=-T^{(1)}v,\\
v^{(2)}&=\big((T^{(1)})^2-T^{(2)}\big)v,\\
v^{(3)}&=\big(-T^{(3)}+T^{(1)}T^{(2)}+T^{(2)}T^{(1)}-(T^{(1)})^3\big)v .
\end{aligned}
$$
The coefficients of $T\sum_{k\ge0,\ \mathrm{instanton\ orders}}e^{2\pi i k\tau}v^{(k)}$ at orders two and three are
$$
\begin{aligned}
v^{(2)}+T^{(1)}v^{(1)}+T^{(2)}v&=0,\\
v^{(3)}+T^{(1)}v^{(2)}+T^{(2)}v^{(1)}+T^{(3)}v&=0 .
\end{aligned}
$$
Multiplication by $b T^{-1}Q^{(0)}$ gives the full zero residuals
$$
\begin{aligned}
Q^{(2)}v+Q^{(1)}v^{(1)}+Q^{(0)}v^{(2)}&=0,\\
Q^{(3)}v+Q^{(2)}v^{(1)}+Q^{(1)}v^{(2)}+Q^{(0)}v^{(3)}&=0 .
\end{aligned}
$$
The check in [verify.py](verify.py) expands the charges independently by the marked equation in ordered words. It retains the vacuum inverse at both orders. Multiple pointlike cores give disjoint and nested subtractions by the same sewing law. With one marked insertion there is still only one mark-current collision. A cluster containing neither marked field is in the underlying theory. A cluster containing one renormalizes that insertion and a cluster containing both belongs to the local extension. An annulus cannot collide with an endpoint. These alternatives are unaffected by the number of cores or by a splitting into separated centres. This uses the action principle on the **total** correlator before expanding, so no product assumption on the measure over the interior of multi-instanton moduli space is necessary.

The chiral argument alone does not exclude a pure anti-instanton coefficient. [The scalar Ward test](DRESSINGS.md) treats both orientations and mixed orders on the stated channel. Higher orders here do not supply the complete physical survivor manifest for the separate [L-E07](../../research-roadmap/unified/MILESTONES.md#l-e07) test.

## Reproduction

From this directory, using Python 3 with assertions and a complete checkout, run

```sh
python3 -B -S verify.py
python3 -B -S review.py
```

The first check verifies the channel, exact form reductions, extension, mark and ordered cancellations. The second reads native charges independently and checks the alternative exclusion. [receipt.txt](receipt.txt) also records the fresh Cartan computation and full mixing-column check. The physics of the Ward identities and the local subtraction is in the derivations above, outside the arithmetic tests.
