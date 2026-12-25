# A state acquires an ancestor when a current is restored

[Statement](README.md) · [Formula](OPERATOR.md) · [Equations in words](bridge.py) · [Torus weights](restored.py) · [Physical index](PHYSICAL.md)

Keep $q=-1$. The variable $h$ multiplies the sum of cubes in the [superpotential](README.md#a-flavour-symmetry-can-change-extension-without-removing-a-state). The variable $\hbar$ counts loops. Use the [trace columns and derivative signs](OPERATOR.md).

The diagonal change $X\mapsto X,\ Y\mapsto-Y,\ Z\mapsto0$ has current $R=\operatorname{Tr}(XA-YB)$. With $H=\operatorname{Tr}(X[Y,Z])$,
$$
 \mathbf Q R=c_0h\big(\operatorname{Tr}X^3-\operatorname{Tr}Y^3\big),\qquad
 \mathbf Q H=0 .
$$
Write $\rho=\Phi(X^3-Y^3)$ for the scalar identity and $T=(\operatorname{Tr}X^3-\operatorname{Tr}Y^3)H$ for the product in this calculation.

For each triple write $\widehat O=O_0+\hbar(c_1/c_0)O_1$. Define
$$
\begin{aligned}
 U&=\widehat O(Y,Z;X)-\widehat O(Z,X;Y),\\
 V&=RH-\hbar\,\frac{c_1}{c_0}
      (1-P)(1-\sigma_{YZ})(1-\mathsf C)(1-\tau)
         \operatorname{Tr}(X_-YZL_+).
\end{aligned}
$$
Here $P$ cycles the flavours, $\sigma_{YZ}$ exchanges the last two and $\tau$ exchanges dots. At $h=0$ the leading undotted term of $V$ is the current product. The equation below only uses this explicit completion.

A third column uses $\{M,N\}=MN+NM$ for the anticommutator,
$$
 K=\operatorname{Tr}\left[Y\left(\{[B,X],X^2\}
              -\tfrac12\operatorname{Tr}(X^2)[B,X]\right)\right]
      +(X\leftrightarrow Y,\ A\leftrightarrow B).
$$
Before imposing four-colour identities the [exact equations](bridge.py) are
$$
\begin{aligned}
 \mathbf Q U&=3c_0h\rho,&
 \mathbf Q V&=c_0hT,&
 \mathbf Q K&=c_0(\rho+T/3),\\
 \mathbf Q(U+V-3hK)&=0 .
\end{aligned}
$$

* At $h=0$, both $U$ and $V$ extend.
* At $h\ne0$, the displayed combination extends. Neither $U$ nor $V-3hK$ extends separately. At four colours $\rho=0$, so both are closed. Their outside cosets are opposite.

For every finite $h$ the undotted incoming rank in the two nontrivial cyclic characters at $D=1$ is 18. Adjoining two cyclic copies of $U$ gives 20 and adjoining two copies of $V-3hK$ gives 22. [Polynomial diagonalization](bridge.py) leaves only constant pivots. Thus the extending sum is nonzero at every finite $h$, and the two diagonal directions account for two independent changes at zero.

## A scalar test for the missing partner

At $h=0$ use the Pauli matrices $\sigma_i$ and take five traceless colours
$$
 X=\operatorname{diag}(\sigma_1,1,1,-2),\quad
 Y=\operatorname{diag}(\sigma_2,0,0,0),\quad
 Z=\operatorname{diag}(\sigma_3,0,0,0).
$$
Additional zero entries are allowed. The matrices are Hermitian and hence D-flat. Each pair anticommutes, so all three F terms vanish before trace projection. Since $[\sigma_2,\sigma_3]=2i\sigma_1$,
$$
 H=4i,\qquad \operatorname{Tr}X^3=-6,\qquad
 \operatorname{Tr}Y^3=0,\qquad T=-24i,\qquad \rho=8i .
$$
The scalar values are for the displayed polynomials at parameter four, without imposing the identities. On transport to $N$ colours both values acquire $(4/N)^2$. In $\rho$ the one-trace fourth-power term vanishes on these matrices. This detects the nonzero scalar obstruction at the restored point. Every tree boundary into the scalar row vanishes on the test. In particular the $h$ derivative of $\mathbf Q U$ at zero cannot be removed by changing the first coefficient of an extending family in $h$ while holding its initial class fixed.

## The restored directions at both ranks

At $h=0$ a continuous torus rotates the three scalars with product of phases one. Its neutral operators have all three scalar counts minus corresponding dual counts equal. The ghost and gauge antifield carry zero torus weights. Restrict to $D=1$ and the two nontrivial characters of $P$ together. The [tree ranks](restored.py) give

| Weight sector | Undotted fermions | Dotted fermions | Translations among them | Scalar bosons at four / larger |
|---|---:|---:|---:|---:|
| Neutral | 6 | 2 | 0 | 0 / 0 |
| Nonzero | 2 | 6 | 4 | 0 / 2 |

In the neutral undotted sector start with the ten incoming columns. After projection to the two cyclic characters, adjoining the cyclic orbits of
$$
 \operatorname{Tr}(X^2)\operatorname{Tr}([Y,Z]A),\qquad
 RH,\qquad U_0
$$
gives ranks $12,14,16$, respectively. Here $U_0$ is the undotted part of $U$. The two neutral dotted directions are the relative derivatives of $\operatorname{Tr}(YZ)$ paired with $\operatorname{Tr}(XL_\pm)$ and their cyclic transforms. In the nonzero weight sector the undotted products use $\operatorname{Tr}(YZ)$ instead of $\operatorname{Tr}(X^2)$ and the derivatives use $\operatorname{Tr}(X^2)$ instead of $\operatorname{Tr}(YZ)$. These and translations exhaust the charged fermions.

Thus the only primitive in each restored character is neutral under the continuous torus. Its higher-colour counterpart is in the sector with no opposite-statistics states.
