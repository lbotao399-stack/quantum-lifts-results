# The odd symplectic contour at charge five

[Normalization](SP.md) · [Contour identity](PINCH.md) · [Root comparison](SHORT.md) · [Direct test](five.py)

For the symplectic characteristic polynomial $P(x)=\prod_j(x^2-u_j^2)$ and $L=P'/P$, the charge-five mass derivative is

$$
-\frac{P(2)}{5P(3)}\,[6+12L(2)-8L(3)] .
\tag{14}
$$

It differs from the long-root sum (10) by $-6/5$. Indeed for $pq=5,\ p+q=h,\ d=q-p$, the expression

$$
-\left.\left(\frac h5+\frac{d^2}5\partial_h\right)
\frac{P(d/2)}{P(h/2)}\right|_{h=6}
$$

equals (14). Before the derivative the residue at $2u_i=h$ is $10S/h$ with $S$ as in (11). The operator gives exactly (11) and there are no other positive poles. The limit at infinity fixes the constant. Hence the full charge-five coefficient of the integrated correlator is the lattice coefficient at all ranks.

## Contour proof

Use $F,V,b$ of [the two-contour calculation](PINCH.md) for type $C$. The odd instanton group contributes an additional factor $V(x)V(y)$ and an additional mass and characteristic factor. At charge five

$$
Z_5=-\frac{b^3 P(\mu)}{4(1-e^2)^3(1-\mu^2)^2P(1)}
\int\frac{dx\,dy}{(2\pi i)^2}\,
 F(x)F(y)V(x)V(y)V(x+y)V(x-y).
$$

Take $e=0$ with $\mu\ne0$ after prescribing the poles. Equal selected poles are enclosed together. We need only the terms with order at most $-4$ in $\mu$ in the integral. Start with every $V$ selecting its poles near $+1$ as the reference. Restore the two negative selections $c=-1\pm\mu$ in each factor by the contour change of [the preceding calculation](PINCH.md). Write $v_c$ for the residue of $V$ at $c$. It has a pole of order three in $\mu$.

First restore $V(x+y), V(x-y)$, keeping the two axial factors $V(x),V(y)$ on the reference contour. The reference integral is regular. In the single changes the new shifted axial poles at the nonzero clusters near $1,3$ have the same selection as the reference interactions. The small poles from the two fixed factors cancel as before. A combined contour about each cluster is regular, so these terms have order at least $-3$. In the double change, equal choices give zero from $V(0)$. The evaluation against the other axial factor can be made first with its poles displaced independently, then continued. Unequal choices evaluate the axial product at $1,\mu$ up to signs. There $V(1)$ must be treated before setting $e=0$ because two selected reference poles lie at $1\pm e$. The following cancellation implements this specialization.

At general $e$ the value $V(1)$ has a factor $1/(e^2\mu^2)$ while $V(\mu)$ has the factor $\mu^2[(\mu^2-(e+\mu)^2)(\mu^2-(e-\mu)^2)]=\mu^2 e^2(e^2-4\mu^2)$. The other denominators in $V(\mu)$ are units near the origin. Thus $V(1)V(\mu)$ has order at least two after setting $e=0$. The small factor $F(\mu)$ has order four, so the double change contributes nothing at the required order.

Now restore the axial factors. Changing both gives zero. For equal pole choices the argument of one interaction is zero and for unequal choices the argument of the other is $\pm2$. For a single change we get

$$
4\sum_{c=-1\pm\mu}v_c F(c)
\int\frac{dy}{2\pi i}\,F(y)V_{\rm ref}(y)V(y+c)V(y-c),
$$

where the four counts the two axes and the two evaluations under reflection. The subscript specifies only the contour. Near $y=0$ the factors $F(y),V(y)$ have orders at least four and six on $|y|$ of order $|\mu|$, and each shifted interaction has order at least $-4$ away from its poles in the rescaled variable. More explicitly, the two denominators at zero cancel the $y^2$ factor, and the poles at $\pm\mu$ cancel $(y^2-\mu^2)^2$. This leaves only separated poles at $\pm2\mu$ in this cluster. Their residues are of order at least three, hence negligible. The remaining collisions across the contour are near $y=\pm2$.

Move the selected poles at $y=c+d'$ with $d'=-1\pm\mu$ to the reflected side, so the poles near each of $\pm2$ are grouped on one side. The combined contours give no required term. The residue changes count both signs and give $V(c+d')=0$ for unequal choices. The only terms of order at most $-4$ are therefore those of

$$
8\sum_{c=-1\pm\mu} v_c^2 F(c)F(2c)V(2c)V(3c).
$$

In this reasoning a potential coincidence of labels in a product can always be resolved first by displacing an independent pole pair of the axial factor, keeping its numerator fixed. The identities are rational before specialization.

## The remaining derivative

Set $c=-(1+t)$, $t=\pm\mu$. The characteristic factors of $P(\mu)F(c)F(2c)/P(1)$ telescope to $P(2+3t)/P(3+2t)$. If $H_*(x)$ is $F(x)$ with its characteristic quotient omitted, the scalar multiplying that ratio after removing $m^2/2$ from $Z_5$ has the following Laurent terms,

$$
-4 b^2 v_c^2 V(2c)V(3c)H_*(c)H_*(2c)
=-\frac{2}{5t}-\frac35+\text{terms divisible by }t
$$

at $e=0$. For example the five factors $t b\,v_{1+t},V(2+2t)/t,V(3+3t),H_*(1+t),H_*(2+2t)$ have constant terms $3/32,512/81,3645/4096,16/9,256/225$, respectively. Their logarithmic derivatives at zero are $10/3,-25/6,3/5,-4/3,-4/15$. Summing both signs gives (14). The regular prefactor $(1-\mu^2)^{-2}$ does not change it.

[Checks](five.txt) compare the independent full two-variable Fourier formula with the remaining terms, (14) and the root sum on 42 rational tests. All charge-five series have zero coefficients below order two. Python with python-flint is required.

~~~sh
set -eo pipefail
python3 -Bu five.py | diff -u five.txt -
~~~
