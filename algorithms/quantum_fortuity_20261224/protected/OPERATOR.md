# A quartic matrix variation for each flavour direction

[Statement](README.md) · [Completeness](PROOF.md) · [Formula check](covariant.py) · [Short representatives](operators.py)

Use the zero-form letters $\gamma_i=(X,Y,Z)$ and trace-dual fermions $\beta^i=(A,B,C)$ in the [rational trace columns](../CUBIC.md#the-operator). Each matter dual and gauge antifield in a column carries the source factor $i$. Use $D_0,D_1$ for the split and ordered triangle after removing the [common graph factors](../RELATION.md#how-to-check-the-matrices) $c_0,c_1$. Thus $Q_0=c_0D_0$ and $Q_1=c_1D_1$ in these coordinates. Write $\partial_\pm=\partial_{+\dot\pm}$ and $L_\pm=\partial_\pm c$ for the two ghost jets. The antichiral gaugino is represented by $-L_\pm/2$.

For scalar linear forms $U,V,W$ take the change of variables
$$
 L(T)=\det(U,V,T)W .
$$
The determinant uses the ordered basis $X,Y,Z$. This spans all endomorphisms as the triple varies. The trace is $\det(U,V,W)$. Linear combinations of the following formulas use the same combinations of triples. Six choices $(X,Y;Y)$ and permutations, and two differences of cyclic choices $(X,Y;Z)$, give the eight traceless directions.

The ordinary current $J_L=\operatorname{Tr}(\beta^i L(\gamma_i))$ obeys
$$
 D_0J_L=L\bar W,\qquad D_1J_L=4N\operatorname{tr}(L)\operatorname{Tr}(L_-L_+) .
$$
Here $N$ is the number of colours and the lowercase trace acts on flavour. The second equation is the [two-commutator formula](../massey/ANOMALY.md#matrix-derivative).

## The scalar identity

For a traceless matrix $T$ with scalar flavour coefficients define the linear map $\Phi$ on symmetric cubics by polarization of
$$
 \det(U,V,T)\,\Phi(T^3)
 =
 \operatorname{Tr}\!\left([U,V]
 \left(T^4-\tfrac12\operatorname{Tr}(T^2)T^2
                -\tfrac13\operatorname{Tr}(T^3)T\right)\right).
$$
The right side is alternating in $U,V$ and vanishes when either equals $T$ by cyclicity. Its three components with $(U,V)=(Y,Z),(Z,X),(X,Y)$ are therefore proportional over the field of fractions to the three coefficients of $T$. Those coefficients are relatively prime, so the common quotient is polynomial, homogeneous of degree three. At four colours the omitted constant term of the characteristic equation has zero trace against a commutator. Hence $\Phi$ vanishes after evaluation.

Write $H=\operatorname{Tr}(X[Y,Z])$. In formal words the part of $\Phi(T^3)$ with two cubic traces is $-H\operatorname{Tr}(T^3)/3$. This proves injectivity before finite identities.

## The source

Use the following column at colour parameter four before imposing the identities.
$$
\begin{aligned}
 O_0(U,V;W)={}&
 \operatorname{Tr}\!\left([U,V]
  (W\beta^i\gamma_i+\gamma_i W\beta^i+\beta^i W\gamma_i+\gamma_i\beta^i W)\right)\\
 &-\operatorname{Tr}(W\gamma_i)\operatorname{Tr}([U,V]\beta^i)
 -\operatorname{Tr}(W\beta^i)\operatorname{Tr}([U,V]\gamma_i)\\
 &-\tfrac13\operatorname{Tr}(\gamma_i\beta^i)\operatorname{Tr}([U,V]W).
\end{aligned}
$$
The last term cancels on traceless combinations. To compute the variation it suffices to use $\bar W=\operatorname{Tr}(T^3)/3$ for $T=t^i\gamma_i$. Then
$$
 D_0\beta^i=t^i\left(T^2-\tfrac14\operatorname{Tr}(T^2)1\right).
$$
Inside the commutator trace the substitution gives
$$
\begin{aligned}
 &WT^3+TWT^2+T^2WT+T^3W
  -\tfrac12\operatorname{Tr}(T^2)(WT+TW)\\
 &\hspace{10pt}-\operatorname{Tr}(TW)T^2
  -\operatorname{Tr}(T^2 W)T-\tfrac13\operatorname{Tr}(T^3)W .
\end{aligned}
$$
This is the directional derivative of the matrix polynomial above along $W$. Differentiating the determinant and the symmetric cube separately gives, for an arbitrary symmetric cubic,
$$
 D_0O_0(L)=3\Phi\big(L\bar W+\operatorname{tr}(L)\bar W\big).
$$
The endomorphism $L\mapsto L+\operatorname{tr}(L)1$ acts as one on traceless changes and as four on scalar changes. Thus the tree construction realizes every infinitesimal linear variation.

## The correction

Write $V_\pm=\partial_\pm V$, $W_\pm=\partial_\pm W$. Let $\tau$ exchange the two dotted signs and $\sigma$ exchange the arguments $U,V$ while holding $W$ fixed. Use the unaveraged antisymmetrizations
$$
\begin{aligned}
 O_1(U,V;W)=(1-\mathsf C)(1-\tau)(1-\sigma)\Big(&
 11\operatorname{Tr}(UV W_- L_+)
 -\operatorname{Tr}(UV_-)\operatorname{Tr}(W L_+)\\
 &+\tfrac{32}{3}\operatorname{Tr}(UV_-W L_+)\Big).
\end{aligned}
$$
On the eight traceless combinations the [word equations](covariant.py) are
$$
 D_1O_0+D_0O_1=0,\qquad D_1O_1=0.
$$
The triangle on $O_0$ only contracts a matched scalar and dual. The split on $O_1$ uses only gauge terms. Neither depends on the cubic. The direct second action on $O_0$ would require six scalar slots on three letters, which have at most four. Later actions are excluded by the same grading. Consequently
$$
 \mathbf Q\left(O_0(L)+\hbar\,\frac{c_1}{c_0}O_1(L)\right)
       =3c_0\Phi(L\bar W),\qquad \operatorname{tr}(L)=0 .
$$
This is an equation before finite evaluation. It gives a nonzero outside coset exactly when $L\bar W\ne0$ by the [extension test](PROOF.md#regularity-in-colour).

## Dependence on the representative

At pure cubes [shorter leading representatives](operators.py) have triangle images of rank eight. Images of tree boundaries made only from matter have rank 17, rising to 25 on adjoining these eight. Allowing gauge antifields already gives rank 25. Explicit boundaries in `primitives()` remove the triangle for the two seeds, hence for all eight by permutations and linearity. The resulting completions can differ by a closed dotted state. The invariant assertion concerns the outside coset.
