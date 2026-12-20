# Third differentials with zero, one and two scalars

In the relative holomorphic jets of undeformed $\mathcal N=4$ SYM take the defining trace
$S=\operatorname{Tr}_N(\bar\lambda_{\dot+}\bar\lambda_{\dot-})$ of $SO(N)$.
The one-scalar targets at levels 35 and 41 are both hit. At $SO(13)$ level 46 the third map has rank **two** on the two-dimensional quotient. The independent $SO(14)$ witness below also fixes the normalization of the pure benchmark.

## Five pure first hits

Use the [native Pfaffian](../orthogonal_descent_20261219/FIRST.md) and its [determinant extraction (4)](../orthogonal_descent_20261219/RESOLVENT.md#native-determinant-extraction). For power $p$ the row $R_r$ extracts the ordered six single markers, $t^{p-r-3}$ for the unlabelled mixed paths and the order-$r$ determinant derivative on the scalar markers. The source starts with the odd-trace primitive $h(R_3)$, with $Q_0h(R_3)=R_3$ before specialization. Keep this unit coefficient on the native row. The [earlier source](https://github.com/lbotao399-stack/quantum-lifts-results/blob/e1d184d388c588c0a5a825a19ecbca4e24427242/reviews/dot-orthogonal-d3/REPLAY.md) with coefficient $-921600$ at $(13,7)$ is a different choice.

The two rows at grades $r=2,3$ have Pfaffian degrees $p+7,p+9$, both greater than $N$. The two columns at remaining grades $s=0,2$ are **whole trace polynomials** $C_0=S^p/4,C_2$ with the higher corrections in $C_2$ included. For $m=p-r-3$, $D_r=r!(r+1)!(r+2)!/2$, the two rows are
$$
\frac{m!}{2^mD_r}R_r\equiv
\hbar^r M_{r,0} C_0+\hbar^{r-2}M_{r,2}C_2,\qquad
M_{r,s}=[x^{r-s}](1+2x)^{p+2r+2-N}(1+x)^m .
$$
The congruence is modulo the images of $Q_0+\hbar Q_1$ on words with one second jet. Here $\hbar$ records the relative supercharge order. Every incoming correction has one excess Taylor slot over letter number. For $k\ge2$ the $k+1$ inputs of $Q_k$ can supply at most $k+2<3k$ flavour slots, so the congruence includes every active kernel.

In the table $u,v$ are the native weights solving
$u\hbar R_2+v R_3\equiv\hbar^3 S^p/4$. The last column gives $d_3[h(R_3)]$ in units of $[S^p]$.

| $N,p$ | Rows of $M$ | $u$ | $v$ | $u/v$ | $-1/(4v)$ |
|---|---|---:|---:|---:|---:|
| 11,6 | $(2,1),(8,6)$ | $1/192$ | $-1/34560$ | $-180$ | $8640$ |
| 12,7 | $(5,1),(20,7)$ | $7/4320$ | $-1/259200$ | $-420$ | $64800$ |
| 13,7 | $(1,1),(4,5)$ | $5/288$ | $-1/17280$ | $-300$ | $4320$ |
| 13,8 | $(9,1),(38,8)$ | $1/816$ | $-1/587520$ | $-720$ | $146880$ |
| 14,8 | $(3,1),(12,6)$ | $1/192$ | $-1/103680$ | $-540$ | $25920$ |

For example in fourteen colours the first correction is the negative sorting primitive of $Q_1h(R_3)+540R_2$. Its ordered value vanishes by the [first-image formula](../orthogonal_descent_20261219/FIRST.md) with $r=3,m=2$ and three choices of the marked path. Take the next correction to be the negative odd-trace primitive of the first correction's $Q_1$ image. The stable third residual has ordered class
$$
-8640\big(6-540/60\big)S^8=25920 S^8.
$$
Equivalently, subtract the two relations to get
$$
 R_3-540\hbar R_2\equiv -25920\hbar^3 S^8 .
$$
This specifies the witness using only divided adjacent exchanges and odd-trace reversal. The two methods of extraction are checked against each other in [replay.py](replay.py). The [native moments](../orthogonal_descent_20261219/THIRD.md#trace-calculation) give unmarked and marked pairs $(2,1),(10,5/2),(2,1/2),(19,3),(6,1)$ in table order. Each gives the last column by $-8640$ times the first entry plus $-8640\,u/(60v)$ times the second.

For the lower bound, the [path filtration](../orthogonal_descent_20261219/RELATIONS.md#the-path-filtration) requires $0\le e\le p+2r+2-N$ for the defect $e$ of any contributing identity. Grades zero and one are empty. At grade two the upper bound and the ordered lower bound are both one at defect zero. If defect one is present, both are again one there, from the single higher label of length four with two gauginos. Thus ordering is injective on the full necessary quotient, of dimensions $2,2,1,2,1$. An earlier incoming primitive would need a grade-two relation of zero ordered value. Modulo a classical variation of an identity it vanishes. Its quantum remainder is a grade-one identity and has already been retained. This uses [the complete finite-identity reduction](../orthogonal_descent_20261219/RELATIONS.md), including arbitrary homogeneous corrections and the specified stable comparison hypotheses. Reflection commutes with the equations, so odd invariants cannot change the even answers at twelve and fourteen colours.

## One scalar

Let $A=\phi^1$. Write $\bar P_{\dot-}$ for the [corrected reverse shear](../n4_d2_20261219/WARD.md) from minus to this flavour. It has the leading replacement and its two-input line correction. Anticommutation with the total charge sends a chain with residual $\hbar^3 cS^p$ to one with third residual
$$
-c\,\bar P_{\dot-,0}S^p
=pc\,S^{p-1}\operatorname{Tr}_N(\bar\lambda_{\dot+}A).
$$
The sign in $\bar P_{\dot-,0}S=-\operatorname{Tr}_N(\bar\lambda_{\dot+}A)$ comes from crossing the first odd letter. The correction acts on the source and its corrections. It cannot enter the leading term of the residual. The strict forward replacement returns the target to $S^p$ up to the native odd sign, so any earlier hit would give an earlier pure hit. The [independent one-scalar transpose](https://github.com/lbotao399-stack/quantum-lifts-results/blob/6a6f5a708ab1f73f00f8baafd9a133e824fe8238/algorithms/dual_singlets_20261118/orthogonal_glueballs/one_scalar/README.md) also excludes both earlier images.

| $N$ | $j$ | $p$ | $d_3$ coefficient | Earlier relation counts | Minor modulo $1000003$ |
|---:|---:|---:|---:|---|---:|
| 11 | 35 | 6 | $6\cdot8640=51840$ | $0,0,123$ | 797069 |
| 13 | 41 | 7 | $7\cdot4320=30240$ | $0,0,17$ | 376015 |

## Both quadratic directions

At $SO(13)$, $j=46$, take the ordered coordinates
$$
S^7\operatorname{Tr}(A^2),\qquad
S^6\operatorname{Tr}(\bar\lambda_{\dot-}A)
   \operatorname{Tr}(\bar\lambda_{\dot+}A),\qquad
S^6\operatorname{Tr}(\bar\lambda_{\dot+}\bar\lambda_{\dot-}A^2).
$$
The [two complete first rows](https://github.com/lbotao399-stack/quantum-lifts-results/blob/6a6f5a708ab1f73f00f8baafd9a133e824fe8238/algorithms/dual_singlets_20261118/orthogonal_glueballs/scalar_multipliers/README.md) are $-60,-30$ times $(1,-2,-18)$. The strict double replacement gives the covector $(2,1,0)$ on the surviving $S^8$ line. The [second transpose](https://github.com/lbotao399-stack/quantum-lifts-results/blob/6a6f5a708ab1f73f00f8baafd9a133e824fe8238/algorithms/dual_singlets_20261118/orthogonal_glueballs/quadratic_so13/README.md) for $(18,0,1)$ has 2809 terms. At weight $(5,5;4,2,2)$ its 46 path types yield 1848 zero-weight components, 208 representatives modulo the auxiliary raising image, and rank 20 both before and after appending the second pairing. The two covectors therefore annihilate all earlier images. The quotient dimension on the third page is exactly two.

Multiplying the $(13,7)$ equations by $\operatorname{Tr}(A^2)$ gives $4320(1,0,0)$. The [spectator exchange calculation](../orthogonal_descent_20261219/RESOLVENT.md#the-equations-and-multiplication-by-spectators) supplies the primitives for cross-trace terms. This is the product hit.

On the independent $(13,8)$ chain use $\bar P_{\dot+}\bar P_{\dot-}$, both corrected, in that order of composition. The two anticommutation signs cancel. On the terminal residual
$$
\begin{aligned}
\bar P_{\dot+,0}\bar P_{\dot-,0}S^8
&=-8\,\bar P_{\dot+,0}\big(S^7\operatorname{Tr}(\bar\lambda_{\dot+}A)\big)\\
&=-8\big(S^7\operatorname{Tr}(A^2)+7 S^6
 \operatorname{Tr}(\bar\lambda_{\dot-}A)\operatorname{Tr}(\bar\lambda_{\dot+}A)\big).
\end{aligned}
$$
Consequently the determinant of the first-image direction and the two third columns is
$$
\det\begin{pmatrix}
1&4320&-1175040\\
-2&0&-8225280\\
-18&0&0
\end{pmatrix}
=1008\cdot4320\cdot146880
=\boxed{639597772800}.
$$
Both classes are removed. All displayed targets have only one scalar flavour or none, so their positive outgoing operations vanish.

## Replay

Use Python 3.13 with python-flint, NumPy and SciPy. From this directory run

~~~sh
python3 -B replay.py
python3 -B earlier.py
~~~

The first command uses the current public native drivers, both rational extractions and the literal signed substitutions. The second reads the 21 [pinned Git blobs](archive.json) at `6a6f5a708ab1f73f00f8baafd9a133e824fe8238` into a temporary directory. For a checkout without the archive in its history use `--archive PATH` pointing to `algorithms/dual_singlets_20261118` at that revision. All five outputs are checked by digest. See [receipt](receipt.txt) and [exact rows](results.json).
