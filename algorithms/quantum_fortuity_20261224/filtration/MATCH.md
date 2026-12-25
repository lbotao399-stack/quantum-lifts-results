# How many coefficients can a higher-rank operator match?

[Two regular maps](README.md) · [One-page test](../MATCHING.md) · [Rank calculation](CHECKS.md)

Suppose a finite operator survives. Fix a positive integer $\ell$ and a nonnegative integer $k$. Ask for a universal operator agreeing with the first $\ell$ coefficients of some representative of its fortuitous coset and solving **another $k$ equations** without a matching condition. For $\ell=1,k=1$ the two leading classes must agree and the universal first correction is free to differ from the finite one.

## Statement

Use the [surjective comparison and torsion conventions](README.md#two-successive-maps) on free cochains over power series. The regular fortuitous quotient identifies by $\bar\delta$ with $L=\operatorname{im}\bar\delta$. Write $V=\ker\bar i$ in degree $g+1$. Write $T_U,T_I,T_F$ here for the torsion in **degree $g+1$ cohomology** of the three complexes. The exact sequence gives
$$
 K=V/L \ \simeq\ \ker(e:T_U\to T_F)/iT_I.
$$
For a module $B$ write $B[\hbar^\ell]$ for the elements annihilated by $\hbar^\ell$. All possible matches in $L/\hbar^\ell L$ lie in
$$
 \frac{L\cap\hbar^\ell V}{\hbar^\ell L}
 \ \xrightarrow{\ \simeq\ }\ K[\hbar^\ell],
 \qquad \hbar^\ell y\longmapsto y+L.
$$
Under this identification the **exact subspace** admitting the match and the $k$ further equations is
$$
 \boxed{\ \operatorname{im}\left(
  \ker(e:T_U\to T_F)\cap T_U[\hbar^\ell]\cap\hbar^k T_U
  \longrightarrow K\right).\ }
$$
The intersection is taken **before** quotienting by $iT_I$. Testing for divisibility or annihilation only in $K$ can give an extra direction.

## Proof

Let $x$ be a regular finite cycle representing the requested coset modulo $\hbar^\ell$, with word lift $\widetilde x$. The matching problem asks for a universal cochain $a$ with
$$
 e a=x\pmod{\hbar^\ell},\qquad \mathbf Q a\in\hbar^{\ell+k} U^{g+1}.
$$
Equality through these coefficients up to a finite boundary suffices. Lift its primitive and subtract a full boundary from $a$. Since $e$ is surjective one can absorb an identity into $\widetilde x$ and write $a=\widetilde x+\hbar^\ell b$ for some universal cochain $b$. Then
$$
 \mathbf Q\widetilde x=\hbar^\ell y,\qquad
 y\in I^{g+1},\qquad \mathbf Q y=0,\qquad
 y+\mathbf Q b=\hbar^k z,\qquad \mathbf Q z=0 .
$$
Here $I\cap\hbar^\ell U=\hbar^\ell I$ since $F$ has free cochains. The first equality gives $\delta[x]=\hbar^\ell[y]$. The universal image $i[y]$ is killed by $\hbar^\ell$, evaluates to zero, and equals $\hbar^k[z]$. Hence $\hbar^{k+\ell}[z]=0$, giving the displayed intersection. Division in $V$ is unique because it is torsion free. The map to $K$ takes $\bar\delta[x]$ to the class of $i[y]$.

Conversely lift any element of the intersection by exactness to a class $[y]$ in $H^{g+1}(I)$. Since $\hbar^\ell i[y]=0$, exactness gives $[x]$ with $\delta[x]=\hbar^\ell[y]$. Adjust the lift $\widetilde x$ by an element of $I$ to get the first equation exactly. Membership in $\hbar^k T_U$ supplies $b,z$ for the second equation. This constructs $a$. The map from the displayed subquotient of $L$ is injective because $\hbar^\ell y\in\hbar^\ell L$ implies $y\in L$ in $V$. Every element of $K[\hbar^\ell]$ is obtained by multiplying a lift in $V$ by $\hbar^\ell$. This proves the assertion including the freedom to change the representative of the fortuitous coset.

## Reading off pairing orders

A differential with coefficient $\hbar^r$ between two free generators produces a copy of the power series ring modulo $\hbar^r$ in the target. At fixed charges this follows for the full complex by diagonalizing the incoming differential. Its saturated image is contained in the outgoing kernel by nilpotence and freeness of the next cochain space. Each nonzero diagonal order $r>0$ therefore gives one pair on page $r$.

For $\ell=1$ the theorem takes the parts killed by one power of $\hbar$ in the universal target. Those divisible by $\hbar^{r-1}$ come from pairs of order at least $r$. Evaluate them at finite rank, retain the kernel and remove identities as prescribed. The drop from $k=r-1$ to $k=r$ counts the surviving finite leading directions whose **last possible ancestor** fails at order $r$. The theorem need not select an individual ancestor or a preferred decomposition into pairs.

At [four colours and level 18](CHECKS.md) all universal target torsion is killed by $\hbar^2$. With $394$ fortuitous directions the dimensions of the matchable subspaces are

| Coefficients fixed | $k=0$ | $k=1$ | $k\ge2$ |
|---|---:|---:|---:|
| $\ell=1$ | 22 | 12 | 0 |
| $\ell\ge2$ | 23 | 12 | 0 |

Thus $394-22=372$ reductions have a tree obstruction, $22-12=10$ first lose extension at one loop and $12$ at two loops. For $\ell=2$ the 23 matching classes are multiples by $\hbar$ in $L/\hbar^2 L$, since all nonunit factors of $L$ in $V$ have order one. Only 22 arise by multiplying a tree match by $\hbar$. The last one uses an identity as the first term of its universal ancestor. The count at larger $\ell$ follows by the same formula. For this table the universal complex is specialized in colour **before** imposing trace identities. The [colour regularity checks](CHECKS.md#the-two-lattices) also give the stated matches by families regular at four.

## A minimal example of the last direction

For a two-term complex take independent inputs $E,b$, outputs $Y,z$ and differential
$$
 \mathbf Q E=\hbar Y,\qquad \mathbf Q b=-Y+\hbar z .
$$
Let the identity subcomplex have input $E$ and both outputs. The finite quotient has just the surviving input $b$. In the identity cohomology $[Y]$ is killed by $\hbar$ and $[z]$ is free. In universal cohomology $[Y]=\hbar[z]$ and $[z]$ has order two. Hence $K$ has one dimension and $\bar\delta[b]=\hbar[z]$.

The tree obstruction of $b$ is $-Y$. No multiple of $E$ cancels it at order zero. Nevertheless
$$
 e(E+\hbar b)=\hbar b,\qquad
 \mathbf Q(E+\hbar b)=\hbar^2 z .
$$
The first two coefficients of $\hbar b$ can be matched. Dividing the proposed ancestor by $\hbar$ leaves a pole with residue $E$. This calculation models the exceptional dotted direction, where the identity is a sum of three scalar dressings after subtracting a tree boundary.
