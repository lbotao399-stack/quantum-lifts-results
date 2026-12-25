# Minors, correction freedom and saturation

Use the cochain coordinates of [FRAMES.md](FRAMES.md) and the diagrams of [the proof](README.md). All rank lower bounds in this file come from reduction modulo $p=251$. An exhibited minor or independent set gives the same lower bound over the rationals. A modular nullspace by itself supplies no lower bound on rational cohomology.

## Arithmetic and replay

[linear.py](linear.py) reads the 29 saved minor profiles from [minors.npz](minors.npz). Each key identifies the diagram and source and target signatures, or the concatenations specified below. The suffix `__length` records panel lengths. The suffixes `__row` and `__col` store zero-based indices as first differences within each panel, starting at zero. For successive panels the elimination is
$$
A_{\rm next}=A_{R,C}-A_{R,J}(A_{I,J})^{-1}A_{I,C},
$$
where the current Schur matrix is $A$, the chosen pivot indices are $I,J$ and the remaining indices are $R,C$. For each panel the verifier checks the computed left inverse on the entire square pivot. The determinant of the full minor is, up to permutation sign, the product of the nonzero panel determinants. Solves with the stored factors insert zeros in the free coordinates. Transfers between signatures are recomputed on every row. The larger arguments use only lower bounds from these solves. No random rank upper bound is used.

[field.cpp](field.cpp) represents residues by integers from $-125$ to $125$. Each conventional binary32 matrix product is accumulated in segments of at most 1,024. For every partial sum the absolute bound is
$$
1\,024\cdot125^2+125=16\,000\,125<2^{24}.
$$
The integer products and sums are therefore exact in any summation order. Reduction uses a rounded quotient with a final correction by one modulus. At this bound the error in the reciprocal multiplication is below one half of a quotient unit, so at most one correction is needed. Matrix updates use factors $+1$ or $-1$. The short row operations and colour products are separately reduced. Use ordinary FP32 BLAS, without reduced-precision products or fast-math options. [verify.py](verify.py) also checks products at the segmentation boundaries by integer multiplication and checks the elimination against FLINT.

## The source

At $S$ the number of triples cannot increase under the classical split. The same-triple blocks of $D_{12}$, $D_{13}$ and $D_{14}$ have the following unit minor sizes. Each arrow here removes one pair in the signature and creates two singles.

| $Y$ | Two triples | One triple | No triples | Additional |
|---:|---:|---:|---:|---:|
| 12 | 2,183 | 11,558 | 7,690 | 6 |
| 13 | 520 | 8,980 | 13,860 | 0 |
| 14 | 0 | 3,201 | 12,508 | 0 |

The extra six come from `22223`. Subtract combinations of its pivot columns to clear `2223` on all rows. Apply these combinations to `22222`, then eliminate the pure pivot rows. The residual has rank six. These operations in [ranks.py](ranks.py) give $21\,437,23\,360,15\,709$.

For the other candidate source, [checks/source11.py](checks/source11.py) processes target rows in decreasing number of triples. At fixed weight and length this number determines the signature. Bring in columns with the same number of triples and the kernel from the previous row group. The only surviving contribution from the previous group splits a triple into a single and a pair. All earlier groups have zero component here, since a split removes at most one triple. Record independent rows and pass the kernel down again. In the next differential the input coordinates on recorded rows can be omitted, since the corresponding projected boundaries form a basis on those rows. Even omitting arbitrary columns would still give valid rank lower bounds.

| $Y$ | Successive pivot counts | Bound |
|---:|---|---:|
| 9 | $65+523+480+85+9$ | 1,162 |
| 10 | $0+636+2\,588+1\,512+183$ | 4,919 |
| 11 | $170+3\,745+6\,829+1\,886$ | 12,630 |

The four signature dimensions at length eleven are $806,6\,344,8\,331,2\,068$. Hence
$$
\operatorname{rank}D_{10}(S)+\operatorname{rank}D_{11}(S)
\ge4\,919+12\,630=17\,549=\dim C_{11}(S).
$$
Nilpotence gives equality over both fields, so $H^{11}(S)=0$.

## The first correction

In the $V$ chain, $D_{12}$ has the following triangular minors.

| Input | Output | Size |
|---|---|---:|
| `34 224 233` | `24 33` | 7,640 |
| `2223` | `223` | $26\,320+40\,409$ |
| `22222` | `2222` | 73,341 |

The first block is `hi12`. On a split of a pair leaving a terminal triple, the shape just before that triple is unchanged. `tagend` verifies the decomposition of embeddings and projections by this shape, so the separately transcribed minors are on disjoint diagonal blocks. For $D_{13}$ use `24` to `4`, `223` to `23`, `2222` to `222`, of sizes $467,23\,519,67\,694$. The resulting bounds are $147\,710,91\,680$.

For $D_{11}(V)$ order the codomain in three groups. The first input group is `44 234 2224 333 2233`, with output `34 224 233`. The middle input and output are `22223` and `2223`, and the last are `222222` and `22222`. No later input reaches an earlier output. Use [filtered.py](filtered.py) with `hi11` for the first group.

| Rows | Diagonal | Additional boundary directions | Additional product directions |
|---|---:|---:|---:|
| First | 30,771 | 0 | 0 |
| Middle | $34\,266+47\,084$ | 10 | 7 |
| Last | 36,694 | 235 | 12 |

Here and for $D_{10}(W)$ below, the calculation proceeds as follows. Start with auxiliary columns in the first input group. Append the specified cycle columns in the codomain, keeping their labels separate. Eliminate the first pivot rows on all columns. Take independent remaining boundary columns on the first group, clear the cycle columns against them and pass the full kernel of this first residual to the next group. Include arbitrary middle input columns on the boundary side. Propagate the actual combinations, including all cross terms. Eliminate middle pivot rows and measure the residual ranks first on the boundaries and then on the concatenation. Apply the kernel of that concatenation to the columns before passing them to the last group. The left-to-right pivot order places the boundary kernel first. On the last group subtract the pure pivot columns and compute the two ranks once more. In $V$ there are 301 initial auxiliary columns and 56 products. `closed` checks all 56 in the entire outgoing complex.

Thus the joint lower bound is
$$
30\,771+34\,266+47\,084+36\,694+10+235+7+12
=149\,079=296\,789-147\,710.
$$
The last equality is the needed upper bound. This proves exhaustion with all homogeneous corrections available.

## The second target at length eleven

The $W$ signature counts, in [target.py](target.py), are

| $Y$ | Signature and dimension |
|---:|---|
| 11 | `25` 1,175 · `34` 3,805 · `224` 26,425 · `233` 42,497 · `2223` 176,703 · `22222` 97,333 |
| 12 | `5` 165 · `24` 8,741 · `33` 7,387 · `223` 112,357 · `2222` 133,802 |

The full transpose test applies $D_{11}(W)^{\mathsf T}$ to the four columns `dual_p,dual_a,dual_b,dual_u,dual_z` stacked by their row signatures `5,24,33,223,2222`, respectively. There are $347\,938$ equations for each dual. In particular `34` tests the **sum** of three contributions into `24,33,223` and `224` tests all contributions into `24,223,2222`.

Choose three triangular minors on the higher jet rows. They have sizes 165 on `25` to `5`, 7,387 on `233 34` to `33`, and 7,731 on `224` to `24`. Next take the 83,402 minor on `2223` to `223` and the 68,464 minor on `22222` to `2222`. This gives 167,149.

The coordinate triples `free_rows,free_cols,free_values` in [witness.npz](witness.npz) specify 144 further input columns on `2223`. Solve on the first of the latter two minors and check exact vanishing of **all** `223` entries. Apply `2223` to `2222` and subtract `22222` columns using the pure minor. The resulting matrix on `2222` is zero on the pure pivot rows and has rank 64. This proves
$$
\operatorname{rank}D_{11}(W)\ge 167\,149+64=167\,213 .
$$
The first six columns of the resulting 80-dimensional nullspace, in [field.py](field.py) order, produce six cycles when the same combinations are taken on both input signatures.

## A classical chain endomorphism

For a Taylor vector write $T$ for appending its slot on the right of one exterior block. For a covector write $L$ for $(k-1)$ times right contraction of a $k$-slot block. Extend each by the odd derivation rule. Right contraction means summing over all possible deleted slots with the exterior sign for moving the slot to the right end. In a divided alternating projection the selected final slot therefore carries coefficient $k(k-1)$ for $L$. A single gives zero.

Both operations anticommute with the classical differential on invariants. For $T$ in the split formula of [KERNEL.md](KERNEL.md), putting the new last slot at the end of the first output of lengths $i+1,j$ contributes the shuffle sign $(-1)^j$ and the split-sign ratio $(-1)^{j+1}$. Putting it on the second output gives split-sign ratio $(-1)^i$, opposite to the derivation sign $(-1)^{i-1}$. The terms with the new slot alone give simultaneous infinitesimal gauge rotation, zero on the invariant. For $L$ take output lengths $i,j$ after deletion. The two placements have the same opposite signs, now with factors $i$ and $j$ respectively. Their sum is the factor $i+j=k-1$ on the unsplit input. Terms deleting an entire single have factor zero. These are identities of the labelled shuffles, so the identical-output division is respected.

Use the induced maps on multiplicities. Between two diagrams differing by one box take the normalized one-slot branching inclusion or projection of [FRAMES.md](FRAMES.md). The two possible intermediate diagrams after lowering $W$ are $(4,4,3,2,2)$ and $(4,4,4,2,1)$. Write $F$ for the sum of the two composites, first $L$ to that diagram and then $T$ back to $W$, as in [products.py](products.py). Each individual reduced map intertwines the classical matrices with the odd sign, by multiplicity-one one-box branching. Hence $F$ commutes with them at every length over the local ring.

## The adjacent lengths

For $D_{10}(W)$ the first group is `35 225 44 234 2224 333 2233` to `25 34 224 233`, denoted `wh10`. The middle and last groups use the same signatures as for $D_{11}(V)$. The auxiliary columns now number 1,110.

| Rows | Diagonal | Additional boundary directions |
|---|---:|---:|
| First | 58,585 | 34 |
| Middle | $14\,179+47\,737+30\,870$ | 445 |
| Last | 28,453 | 416 |

The sum is 180,719. At the first and middle groups also reduce the six cycles and their $F$ images. The first residuals vanish after the additional 34 columns. On the middle group after removing the additional 445 directions, the six reduced cycles are independent, and the six reduced $F$ images are their columns times

$$
\begin{pmatrix}
 -58&42&-65&96&-63&-92\\
 84&83&-32&-3&-12&108\\
 1&-88&46&-101&-75&40\\
 -41&20&-87&-96&-48&-55\\
 -18&-10&-31&110&78&-94\\
 26&91&100&86&-80&68
\end{pmatrix}
\pmod{251}.
$$

All twelve columns are checked closed. The remaining selected boundaries have zero reduced middle component. Since $180\,719+6=347\,938-167\,213$, the selected boundaries and six cycles already span the kernel of $D_{11}$ over the residue field. Thus the displayed matrix induces the actual action on cohomology, even if there are more boundaries. The characteristic polynomial over the residue field is
$$
p_F(x)=(x-14)^2(x-18)^2(x-26)(x-31),\qquad p_F(0)=53 .
$$
The action on length-eleven cohomology is invertible. This argument needs no assertion that this cohomology has dimension six.

For $D_{12}(W)$ the same signatures as at $D_{13}(V)$ give $1\,010+28\,955+65\,270=95\,235$. At most $262\,452-167\,213-95\,235=4$ cohomology directions remain. On the columns numbered $1,3,6,11$ starting at zero among the 56 quadratic product columns, the four duals give
$$
\begin{pmatrix}
98&116&-23&81\\
10&100&-8&44\\
38&1&61&100\\
39&75&-123&-76
\end{pmatrix}
\pmod{251}.
$$
The matrix is invertible. All four products and their $F$ images are closed. The duals vanish on all four images. Thus the four products represent a basis modulo $p$ and $F$ acts by zero on length-twelve cohomology.

## The target over the rationals

Put $A=D_{11}(W)$ and let $B$ be the torsion submodule of its cokernel over $\mathbb Z_{(p)}$. It is a finite module killed by a power of $p$. It carries the endomorphism $F$.

1. The part $B[p]$ killed by $p$ is a quotient of the length-eleven cohomology modulo $p$. For a cycle modulo $p$ choose any lift $v$ and take $[Av/p]$. Changing the lift adds a boundary. A lifted boundary may be taken to be an actual boundary. Every class killed by $p$ arises this way because $p b=Av$ for a representative $b$. The construction commutes with $F$, so $F$ is invertible on $B[p]$.
2. The quotient $B/pB$ embeds in the length-twelve cohomology modulo $p$. A torsion class maps to zero under the next differential since its codomain is free. If its representative reduces to a boundary, subtract a lifted boundary to get $p u$. The class of $u$ is itself torsion, proving injectivity. This is again equivariant, hence $F(B)\subset p B$.

Iteration of the inclusion makes $F$ nilpotent on $B$. Invertibility on $B[p]$ forces $B[p]=0$ and then $B=0$. Therefore the image of $A$ is saturated at $p$, proving its rational rank is 167,213. The four duals lift as in [README.md](README.md), and the four products are genuine rational cycles, so the rational cohomology at length twelve has dimension four. The coordinates of the corrected residual in this basis reduce to $(32,-107,125,0)$ after the common factor is extracted.

As a further check evaluate the first dual on $p_F(F)$ applied to the raw three-input and iterated one-interaction columns. The two values are $-81$ and $70$, so
$$
70-34(-81)\equiv63\equiv53\cdot148\pmod{251}.
$$
