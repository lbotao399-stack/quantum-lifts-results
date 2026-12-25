# A first eleventh differential

[Examples](README.md) · [Cubic residue](SEVENTH.md#full-residue) · [Exact replay](eleventh.py)

For $N=34+d$, $p=17+d$, $d\ge3$ the first incoming order of $[S^p]$ in the [relative terminal complex](../so_d4_20261220/PROOF.md#terminal-complex) of $SO(N)$ is **eleven**. Here $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$ and $N-p-2=15$.

## The earlier-image test

Use the [full space of finite identities](../orthogonal_descent_20261219/RELATIONS.md), with no restriction on earlier corrections. If the grade is $j$, the defect $e$ is at most $2j-15$. All grades below eight are absent. The upper dimensions by defect and the independent ordered dimensions are

| Grade | Upper dimensions | Ordered dimensions |
|---:|---|---|
| 10 | $1,1,3,8,20,52$ | $1,1,3,8,20,52$ |
| 9 | $1,1,3,8$ | zero |
| 8 | $1,1$ | $1,1$ |

The [character calculation](../orthogonal_descent_20261219/cartan_rank.py) is constant throughout the range. Indeed the number of mixed pairs before higher insertions is $m=p-j-3\ge7$. At defect $e\le5$ at most $e$ pairs enter the higher components, leaving a positive quadratic tail. In the skew diagram the rotated complement at the top is then disjoint from the bottom rectangle of width two and height equal to the number of inserted pairs. Extending the intervening tail leaves the character unchanged. There are at most $2e$ scalar slots and two odd translations, so the pole degree is at most $2e+2\le j+2$. Thus no regularity equations are needed. In particular every grade-ten relation of zero ordered value pushes to grade nine, with its first quantum image retained there.

At grade nine the [root calculation](../orthogonal_descent_20261219/NINTH.md#root-calculation-for-these-substitutions) on null substitutions and closed spectators gives the multiplier
$$
 (3-e+(d+5-b')/2)(d+6-b')
$$
on the grade-eight symbol. In fact the size before the first variation is $p+21-e$, and the remaining mixed power is $m-b'=d+5-b'$ for $b'$ pairs on higher components. The multiplier is positive for $b'\le e\le3$. In the [angular calculation](../orthogonal_descent_20261219/NINTH.md#independence), use the determinant to power eight. For superposed pairings of the scalar slots, a cycle of length $2i$ contributes the trace of the $i$-th power of the Gram matrix. With $2k$ slots multiply by the degree $12-k$ term of the Gaussian in that matrix. The ranks on the individual types, in the order of that calculation, are
$$
 (1),\quad(1),\quad(2,1),\quad(1,3,2,2).
$$
They reach the full thirteen. This argument is triangular in defect and number of components, so the grade-eight values of all thirteen directions can be used to eliminate their coefficients.

For the overlap with grade eight take the two divided rows $W_{9,0,0}^{(0)},W_{9,1,0}^{(0)}$ of [the full residue](SEVENTH.md#full-residue) as part of that basis. In output coordinates $(s,i,h)=(8,0,0),(8,1,0)$ they span exactly the two grade-eight symbols. In particular the grade-nine values in these two rows need no other components to perform this cancellation. Each grade uses independent classical symbols for the constant column and the column with one $b$. Set the higher moments to zero, then turn on the mixed quadratic. In the latter test the leading contribution to $b$ has two axial slots. Its pairing with the elementary Gaussian is nonzero by rescaling the axial quadratic, which gives the power $s/2$ of that scale.

In grade order $8,9$ and marker order $0,1$ within each, the matrix on $(8,0,0),(8,1,0),(6,0,0),(6,1,0)$ is
$$
 \begin{pmatrix}
 1&0&d+11&-1\\
 0&1&0&d+8\\
 \frac{(d+6)(d+9)}2&-\frac{3d+17}3&
 \frac{(d+9)(d^2+21d+92)}6&-\frac{3d^2+49d+188}6\\
 0&\frac{(d+4)(d+5)}2&0&\frac{(d+4)(d+6)(d+11)}6
 \end{pmatrix}.
$$
These entries come from $[x^{j-s}b^i](1+2x)^{2j-15-w}(1+x)^{d+14-j-w}(b-x-2x^2/3)^w$ for marker count $w$. Canceling the grade-eight columns cancels all their internal quantum terms. The two remaining grade-six columns give
$$
 \begin{pmatrix}
 -\frac{(d+9)(d^2+15d+53)}3 & d^2+13d+41\\
 0 & -\frac{(d+4)(d^2+11d+27)}3
 \end{pmatrix}.
$$
Both diagonal entries are negative. They are $-428,-161$ at $d=3$. This excludes every incoming image through order ten.

## The chain and the direct test

Use the [twenty-seven divided rows](SEVENTH.md#three-other-eliminations) through grade eleven, omitting $(11,4,1)$. The output determinant at $d=3$ is $642292205486080$. Its forward differences there are nonnegative through the degree bound $63$. Taking the first inverse column and the [sorting primitive](SEVENTH.md#the-determinant-and-the-chain) therefore gives
$$
 d_{11}[V]=-\tfrac14[S^p]\ne0 .
$$
The map at $SO(37)$ has level 120 with source $(11,11,11;9,9)_{50}$ and target $(0,0,0;20,20)_{40}$. The labels give the three flavour counts, two dotted orders and length. All terms in this chain have only one second jet.

Transfer one plane and use the leading primitive in $SO(39)$, again denoted by $V$. The [marked product with the quadratic](SHORTER.md) $D=\operatorname{Tr}_{39}(\Phi f+x_{13}x_{12})$ at level 212 gives
$$
 \begin{aligned}
 (35,22,22;9,9)_{74}&\xrightarrow{d_{11}}(24,11,11;20,20)_{64},\\
 [t_c^{13}f_c^{11}]\,d_{11}[D^{11}V]&=512[S^{20}]\ne0 .
 \end{aligned}
$$
The coefficient takes scalar and field-strength coordinates on the [free plane](PLANES.md#the-surviving-coefficient). Since $39-2(20-11)=21$, the mixed-input argument yields $Q_0Q_{11}(D^{11}V)\ne0$. Thus the direct action is necessary for closure on this leading representative for every choice of earlier corrections. The separate bare action vanishes on the undressed chain.
