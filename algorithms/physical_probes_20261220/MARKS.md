# Rational harmonic frames and a distinguished Taylor position

Use the [path frames](../g2_d2_20261219/FRAMES.md) and the [three-colour radial form](../su3_primary_20261220/RADIAL.md#from-defining-traces-to-the-colour-metric). The compact weights here occur in several transposed diagrams. A mark on just one position can connect different diagrams.

## Both physical equations

At each diagram $t$ and length $Y$, let $G$ be the full cochain Wick form, and $D_-,D_+$ the incoming and outgoing classical matrices. [states.cpp](states.cpp) and [solve.py](solve.py) construct the following stack and its full rational kernel:
$$
\begin{pmatrix}
D_-^{\,t}G\\ D_+
\end{pmatrix}U=0 .
$$
The superscript on $D_-$ is transpose in the real frame. The first independent row and column sets of the stack under the recorded elimination at 251 select a nonsingular square minor. Put the remaining coordinates of $U$ equal to the identity in order, and solve those square equations. The rank is the sum of the two adjacent ranks by positivity and $D_+D_-=0$. The integer test after clearing denominators verifies **all** 183387 equations on the retained columns. The zero multiplicities in [the complete table](PHYSICAL.md#complete-space) require no columns. The [character file](data/branch.json) includes their ranks too.

For each nonzero length the order of the columns is given by `origins` (zero-based offsets) in [forms.json.gz](data/forms.json.gz). The numbers of columns at length seven in this order are

| $t$ | EDB | ECBA | EBBB | DDC | DDBA | DCCA | DCBB | DCBAA | DBBBA | CCCAA | CCBBA | CBBBB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Multiplicity |5|26|15|2|10|9|14|28|15|7|8|4|

Letters A, B, C, D, E denote row lengths one through five respectively. The other columns are EDD at length nine and CBBB at length five. In particular the four CBBBB columns are used together. The selected free coordinates have no stable-versus-fortuitous label.

## Compact highest coordinates

Write $s$ for the number of dotted positions of each sign. Let $\theta=(5-s,4-s,4-s)$ with trailing zeros suppressed, $m=|\theta|$ and $d=m+2s$. In the transposed convention the flavour positions are ordinary and the dots are odd. Dotted spin zero uses $\delta=(2^s)$, the transpose of $(s,s)$. For a partition $t$ write $[t]$ for its tableau module, $f^t$ for its dimension and $g(w)$ for the squared norm of the tableau with successive rows $w$ in the [row-reading convention](../su3_primary_20261220/RADIAL.md#the-tableau-and-wick-factors).

The complete compact highest module of labelled positions is
$$
\operatorname{Ind}_{S_m\times S_{2s}}^{S_d} [\theta]\otimes[\delta].
$$
The sorted position vector has row reading on $\theta$ and column reading on $\delta$. It is the component of the sorted flavour and dotted tensor words in their indicated diagrams. Its squared norm is
$$
c=\frac{f^\theta\,\theta_1!\theta_2!\theta_3!}{m!}
  \frac{f^\delta (s!)^2}{(2s)!}.
$$
Indeed the sorted stabilizer has multiplicity one with the appropriate statistics. In the character formula for the central idempotent the diagonal sum over that stabilizer is its order times this multiplicity.

For $s=0,2,4$ each admitted $t$ occurs once. The sums of the $f^t$ are 2574, 13860 and 126 respectively, exhausting the three induced modules. For a fixed $t$ consider paths starting with the row reading of $\theta$. In their suffix impose the successive contents of the column reading of $\delta$ using the sums of transpositions with the new suffix label. These sums obey $J_{i+1}=\sigma_i J_i\sigma_i+\sigma_i$ where $\sigma_i$ exchanges adjacent labels and $J_1=0$. [branch.py](branch.py) solves the equations by rational elimination. The kernel is one dimensional. Let $v_t$ be the orthogonal tableau idempotent applied to the first supported path in lexicographic row order. In the kernel coordinates $x_w$, with first supported index $i$, its coefficients are
$$
(v_t)_w=x_w\frac{x_i\,g(i)}
{\displaystyle\sum_{\substack{z\\\rm supported\ paths}}x_z^2g(z)} .
$$
This is a coordinate choice in the native Wick form. Every coefficient is in `extensions` in the character file, using one-based row letters.

To specify the corresponding tensor explicitly, send $u\in[t]$ to the compact word with coefficient $\langle v_t,u\rangle$ on the sorted vector. On the remaining tableau coordinates in that same subset extend this row by $S_m\times S_{2s}$ equivariance. On each other choice of dotted positions use the order-preserving shuffle of the two alphabets, applying its inverse first to $u$. Denote the resulting intertwiner by $F_t$. The sorted vector generates its two tableau factors. The content equations ensure that the extended row is well-defined. This describes all signs by the usual signed permutation of the dotted positions. Use this map on the Taylor index of each harmonic column.

By equivariance $F_t^\dagger F_t$ is scalar. Its trace sums over $\binom{d}{m}$ subsets and $f^\theta f^\delta$ orthogonal coordinates per subset. Normalizing each coordinate by its own norm makes every summand $c\langle v_t,v_t\rangle$. Consequently the unmarked multiplier on the original diagram Wick form is
$$
\binom{d}{m}\frac{f^\theta f^\delta}{f^t}\,c\langle v_t,v_t\rangle .
$$

## Last dotted position

First count only subsets in which the last position is dotted. Restriction to $S_{d-1}$ permits a coupling between $t,u$ only through the same predecessor $l$. In tableau coordinates a common prefix $w$ of shape $l$ is extended by the last box in rows $i,j$ to $t,u$ respectively. Relative to the metric on $[l]$, the coupling is
$$
\binom{d-1}{m}\frac{f^\theta f^\delta}{f^l}\,c
\sum_{\substack{w\\\rm common\ tableau\ prefixes}}
(v_t)_{wi}(v_u)_{wj}
\frac{g(wi)g(wj)}{g(w)} .
$$
For the trace on $[l]$ there are $\binom{d-1}{m}$ subsets. Already in the sorted subset the remaining subgroup $S_m\times S_{2s-1}$ acts irreducibly on the two tableau factors, since the rectangle $\delta$ has a single removable corner. Hence each orthonormal coordinate gives the same contraction. The two terminal rows are covectors with weights $g(wi),g(wj)$ and the inverse prefix metric supplies $1/g(w)$. This proves the formula. When $s=0$ this mark is zero. The code verifies idempotence with the full inverse metric and total trace $2s f^t/d$ in each diagram.

There is an independent direct check. [check_words.py](check_words.py) constructs the actual signed induced modules at 1000003. It applies the successive **full** content idempotents to the sorted coordinate, then transports the resulting vector by adjacent exchanges to each specified last corner. For the first supported word $i$ the full idempotent gives $F_t e_i$ times $f^t/(\binom{d}{m}f^\theta f^\delta g(i))$, by applying the adjoint to the sorted coordinate. Here $e_i$ denotes the tableau basis vector indexed by that word. The check pairs the resulting arrays, retaining just subsets with the last slot dotted. It compares 2, 90 and 6 entries, including zeros, with no suffix trace evaluation.

## One marked contraction

In [marks.cpp](marks.cpp) a letter of degree $k$ already has the native vertical-strip embedding in the Taylor path. Equal degrees are exchanged with their complete colour factors. Every one of the $k$ positions therefore has the same diagonal occupation count in the bilinear pairing, and the $m_k$ letters of this size give the same contribution. A single final mark in one such letter must be multiplied by $k m_k$. The linear dependence on $n$ in [the two physical factors](PHYSICAL.md#integrated-local-insertions) requires just this one count per degree. The degree-one letters contribute zero.

Separate the last box of the chosen strip by the native split into $k-1,1$. Carry the box through later vertical strips by the adjacent tableau exchanges, leaving the colour paths untouched. At each step the unmarked predecessor on the two sides must coincide. Contract with its strip norm and the actual colour edge matrix. At the last step insert the preceding last-position coefficient. All equal-size embeddings enter on both sides. The same recursion with the identity on the last slot must reproduce the ordinary form for equal diagrams and vanish for distinct diagrams. This check is applied before restriction to any harmonic vectors.

The [rational product](forms.py) then contracts the resulting rectangular sections against the two full harmonic frames. The prefix factor, factorials and Wick permutations are precisely those of [the original three-colour calculation](../su3_primary_20261220/RADIAL.md#the-tableau-and-wick-factors). Reversing the two sides and marking the last rather than the first equal letter reproduces the decompressed arrays byte for byte. [review_forms.py](review_forms.py) uses explicit Kronecker matrices and verifies all 61353 within-length entries at a separate prime, including the metric, and all harmonic equations. Both contractions use the same exact colour edges, path conventions and single-letter weights.
