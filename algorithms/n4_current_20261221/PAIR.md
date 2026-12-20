# Fixing the two-input coefficient

Use [the current and its shift bound](README.md). At $s=1$ the difference $D_1=[g_{\rm YM}]q+iQ_1/(8\pi)$ has two inputs and two outputs. Both outputs contain a dot. Trees with four legs give two structure constants. By Jacobi their colour tensors on ordered input tests $X,Y$ and output colours $u,v$ are spanned by the ordered pair
$$
\kappa([X,u],[Y,v]),\qquad \kappa([Y,u],[X,v]).
$$
The sum of input sizes is the number of dots and flavours before the operation. At size three a scalar and its complementary matter fermion give two dotted gauginos. Spin zero leaves their colour-symmetric contraction. On the invariant quadratic the ordered coefficient in minus-first order is $-2C_A$, where $C_A$ denotes the adjoint Casimir for $\kappa$. The [physical quadratic residue](../g2_current_20261220/CURRENT.md#fixing-the-size-three-input) is $i C_A/(16\pi^2)$ in the physical charge at power two. Thus
$$
\frac{i C_A/(16\pi^2)}{-2C_A}=-\frac{i}{32\pi^2},
\qquad
4\pi\left(-\frac{i}{32\pi^2}\right)=-\frac{i}{8\pi}.
$$
This fixes the unique tensor before colour contraction. The input size cannot be smaller than three by flavour conservation.

## Colour tests for the split

For output colours $u,v,w$ use the two tensors above with $u,v$ replaced by $[u,v],w$, and repeat cyclically. There are six columns. Invariance and Jacobi give the relation with coefficients $(1,-1,1,-1,1,-1)$. The following five-row tests are the first five columns, after removing the common nonzero metric factor. The omitted column is fixed by this relation. The rows of [colour.py](colour.py) specify all five test colours.

$$
\begin{aligned}
\mathfrak{sl}_3\quad&
\det\begin{pmatrix}
0&0&1&2&1\\-1&0&0&0&2\\-1&1&0&2&2\\-2&-2&-2&-2&1\\0&-4&-1&1&-1
\end{pmatrix}=-11,\\
\mathfrak{so}_5\quad&
\det\begin{pmatrix}
0&0&-2&-2&-2\\0&-2&0&2&0\\0&0&2&0&-2\\2&0&0&0&-2\\0&0&2&2&0
\end{pmatrix}=32 .
\end{aligned}
$$

The first test works in every listed algebra containing $\mathfrak{sl}_3$. In the higher classical groups use its defining action or its action on a three-dimensional space and the dual with the invariant symmetric or alternating form. The long roots of $G_2$ contain $A_2$. For $F_4$ use the differences of the first three coordinate vectors. The second test covers $\mathfrak{sp}_4=\mathfrak{so}_5$. The invariant form restricts to a nonzero multiple of trace on each test algebra by simplicity and compact positivity. In particular, any two of the three pairs of columns are independent.

Fix the two input jet labels. Suppose the output has zero classical split for arbitrary input colours. The [divided-letter split](../g2_current_20261220/JETS.md#the-two-output-kernel) has a coefficient of magnitude one on a polarized join of two nonempty labels with disjoint flavour sets. The sign is fixed by the extraction of their ordered flavour slots and the Koszul signs. When the jet labels agree, polarize the two colour variables before collecting terms. This realizes the graded projection of the two columns, including its multiplicity. It is injective on the allowed graded tensors.

* If a flavour remains, take it off one output as a bare scalar. The other two letters both have dots. Of the three possible joins the one leaving the scalar alone cannot occur. The remaining columns are independent. Hence both coefficients of the original parent vanish. This tests every allowed pair.
* If no flavour remains, let $l\ge3$ be the total number of dots. The output labels are two nonempty multisets of plus and minus dots. In a division into three nonempty parts the three joins have exactly the relation above. A nonzero solution is given by the split of the full single jet coupled to $[X,Y]$. Its second split is zero by Jacobi. Its coefficient on each unordered bipartition is nonzero, including equal labels where the two gaugino jets are odd. Thus within each triple the three parent coefficients must be the same multiple of this solution. This fixes the relative signs and equal-label factors without a choice of ordering for the repeated letters.

For the second case the incidence graph is connected. A part of size at least two may be divided into a singleton and the rest. The same triple joins the original bipartition to a singleton bipartition. Two different singleton types are related using the triple consisting of both singletons and all remaining dots. This also covers $l=3$. The kernel at every magnetic weight is exactly the full single-jet split. Together these form the symmetric spin-$l/2$ representation. The two input letters have at most spin $(l-2)/2$, so a dotted scalar cannot have this image.

## Tests with scalar spectators

The equation available on the physical quotient is $\{Q_0,D_1\}=0$ on singlets. Induct in total input size as in [the higher-order argument](README.md#testing-open-colours-using-gauge-invariants), with scalar inputs first at fixed size.

When a scalar acts with a jet carrying just the two complementary flavours, Lie words in the two other scalar types are inactive with that jet. Pair the two active letters separately with these words. All terms after splitting an input have smaller active size. The two generic scalar values allow arbitrary tests on the active colours. Each output is all-dot, so its split has no scalar spectator dependence. The preceding split calculation gives zero. A scalar with a jet missing a complementary flavour cannot act.

It remains to test one scalar together with a jet carrying **all three** flavours and any number of dots. There is one remaining flavour, that of the scalar. Covariance fixes the flavour dependence since the jet with three flavours is a singlet. The two output labels are a pure dotted jet and a dotted jet of that scalar. Fix an unordered pair of nonempty dot multisets. Split off a bare scalar, and polarize the two resulting pure dotted jets by colours $z,w$. A bare scalar can arise only from splitting the flavoured output. In a fixed order the colour entries for leaving the pure dotted jet $z$ untouched are
$$
\kappa([X,z],[Y,[w,T]]),\qquad
\kappa([Y,z],[X,[w,T]]) .
$$
Here $T$ is the scalar value, $X$ tests the three-flavour input, and $Y$ tests the scalar input. The other two entries exchange $z,w$. Absorb the fixed jet-order signs into the four coefficients. They do not depend on colour or on the choice of scalar flavour. Equal dot multisets impose the alternating polarization on this list, so testing the unrestricted list suffices.

Call the three-flavour jet $F$ and take scalar flavours with values $S,T,U$. Apply the singlet identity to
$$
\kappa(F,S)\,\frac{\kappa(T,T)}2,\qquad
\kappa(F,S)\,\kappa(S,[T,U]).
$$
Subtract the identity on $\kappa(F,S)$ multiplied by the second factor. This removes internal terms even for distinct dotted labels. Terms from splitting $F$ have smaller active size. In the first test set $X=S,Y=T$. In the second set $X=S$ and add the three cyclic choices of active scalar with $Y$ the bracket of the other two in cyclic order. The [four-column matrices](colour.py) then give
$$
\begin{aligned}
\mathfrak{sl}_3\quad&
\det\begin{pmatrix}
1&-1&-1&1\\8&0&0&0\\1&2&-4&-2\\-2&1&-1&2
\end{pmatrix}=-144,\\
\mathfrak{so}_5\quad&
\det\begin{pmatrix}
0&0&2&0\\4&2&-4&-2\\2&2&-2&-2\\-2&0&0&2
\end{pmatrix}=16 .
\end{aligned}
$$
Thus the scalar cases vanish on open colours, including all derivatives of the curvature. This step uses distinct $z,w$ and only gauge-invariant input operators.

Finally pair two nonscalar letters separately with arbitrary scalar words. All competing terms have smaller input size or an already treated scalar input. The output of $D_1$ has no bare scalar. Its split can contain one. To justify the open test in that case, fix generic values of **all** scalar variables. The test words span at each such value. The remaining split, paired with arbitrary input colours, vanishes at these scalar values. Varying them gives the polynomial identity, including its coefficients linear in a bare scalar. The six-column calculation now gives $D_1=0$.

The [independent component checks](verify.py) join ordered inputs using the matrix algebra and separately expand all cyclic words after splitting a jet. From two through seven total output dots they give $6989-6959=30$ kernel dimensions. The all-dot splits contribute $4+5+6+7+8=30$ before spin selection.
