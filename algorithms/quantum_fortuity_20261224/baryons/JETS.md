# A sector where the rank comparison is fixed by mesons

[Result](README.md) · [Current argument](CURRENTS.md) · [Primaries](PRIMARY.md) · [Independent integrals](integral.py)

Keep two disjoint old blocks of $N$ flavours at every colour dimension $M_c\ge N\ge3$, with $2M_c$ full hypermultiplets. Give the old quarks in the two blocks flavour charges $+1,-1$, respectively, the new quarks zero and each antiquark the opposite charge. Write $Q,\widetilde Q$ for the quarks of the first block and antiquarks of the second, respectively. In the sector with flavour charge $2R$ the product and the holomorphic derivative preserve this equality.

## Taking the extremal coefficient

The [Macdonald letter index](https://arxiv.org/abs/1110.3740), equations (4.3)–(4.4), has half-hyper and vector terms
$$
 \frac{\sqrt t}{1-q},\qquad -\frac{t+q}{1-q}.
$$
Here $q,t$ count $h-R-r,R+r$ with $h$ the Schur weight. By the [current argument](CURRENTS.md#lowering-by-either-baryon), all states have $r=0$ and positive index sign. Thus flavour charge never exceeds $2R$ and at equality the only letter terms left are $Q,\widetilde Q$ and the vector contribution $-q/(1-q)$. A product of two extremal states cannot have a lower $R$ component, by this lower bound and the upper bound from $SU(2)_R$ addition. Undifferentiated extremal Higgs fields have no poles with one another since $h\ge R$. Their normal products and derivatives form a commutative differential algebra.

Use $x_i,y_i$ for the fugacities of the $N$ positive quarks and $N$ positive antiquarks, respectively, absorbing their factors of $\sqrt t$. Write $z_i$ for the $M_c$ colour eigenvalues of product one. Set $(v;q)_a=\prod_{j=0}^{a-1}(1-vq^j)$, using all $j\ge0$ when $a=\infty$. The two matter factors are
$$
 \prod_{i=1}^N\prod_{j=1}^{M_c}
 \frac{1}{(x_i z_j;q)_\infty(y_i/z_j;q)_\infty}.
$$
The vector and Weyl measure takes the constant term on the determinant-one torus after multiplication by
$$
 \frac{(q;q)_\infty^{M_c-1}}{M_c!}
 \prod_{\substack{1\le i,j\le M_c\\i\ne j}}(z_i/z_j;q)_\infty .
$$

## Evaluating the integral

Use $P_\lambda$ for Macdonald polynomials with the second polynomial parameter zero, with $\lambda$ a partition padded to the number of variables. In this paragraph $P_\lambda$ is unrelated to the single meson determinant $P$. The Cauchy expansion on $d$ variables uses the coefficient
$$
 b_\lambda=\prod_{i=1}^{d}(q;q)_{\lambda_i-\lambda_{i+1}}^{-1},
 \qquad \lambda_{d+1}=0 .
$$
In the normalized full torus measure the squared norm of $P_\lambda$ is
$$
 \prod_{i=1}^{M_c-1}(q;q)_{\lambda_i-\lambda_{i+1}} .
$$
These are the specializations of [Borodin–Corwin, equations (2.5), (2.8) and section 3.1](https://arxiv.org/abs/1111.4408). The displayed measure divides out the norm of the vacuum. For the determinant-one torus one retains every determinant shift. Indeed a constant term there means equal exponents in every variable. Multiplication by an integral power of the determinant shifts every row by that integer. Thus two partitions pair if and only if they have identical successive differences, with the same norm factor.

All matter diagrams have at most $N$ rows. For $M_c>N$ each ends in a zero so the shifts disappear. Cancelling one Cauchy factor against the norm gives exactly the meson character
$$
 \mathcal I_{M_c>N}(x,y;q)=
 \prod_{i,j=1}^N\frac{1}{(x_i y_j;q)_\infty}.
$$
For $M_c=N$ write the two partitions as $\nu+(a^N),\nu+(b^N)$ with $\nu_N=0$. Here $(a^N)$ means $N$ equal rows of length $a$. Put $x_*=\prod_i x_i$, $y_*=\prod_i y_i$. Independent last rows give factors $x_*^a/(q;q)_a$ and $y_*^b/(q;q)_b$. In the meson character there would instead be one common last row giving $(x_* y_*)^a/(q;q)_a$. Summing these geometric product series gives
$$
 \boxed{\mathcal I_N=\mathcal I_{M_c>N}
  \frac{(x_*y_*;q)_\infty}
       {(x_*;q)_\infty(y_*;q)_\infty}.}
$$

## No hidden relations

Each entry of $M=Q\widetilde Q$ is a current, and these off-diagonal components have regular mutual products. At $N$ colours also use $b=\det Q,\widetilde b=\det\widetilde Q$. Their product is the Higgs relation $b\widetilde b=\det M$ by the extremal $R$ selection. Write $M(z), b(z),\widetilde b(z)$ for formal translation with coefficients $\partial^j/j!$ at order $j$. The proposed algebra consists of their coefficients with the relations
$$
 [z^j]\big(b(z)\widetilde b(z)-\det M(z)\big)=0,\qquad j\ge0 .
$$
At larger rank use just independent meson coefficients.

Truncate after degree $L$. The locus $b(0)\ne0$ is smooth irreducible of dimension $(L+1)(N^2+1)$, by solving for $\widetilde b(z)$. On the stratum where $b(z)$ has order $i\ge1$, its first $i$ coefficients vanish and $L+1-i$ of the opposite coefficients are fixed. Include the identically zero truncation as $i=L+1$. One also has $\det M(0)=0$. This cuts the dimension to at most $(L+1)(N^2+1)-1$. No component can be this small since there are only $L+1$ equations. They form a complete intersection, with no embedded associated primes. Generic smoothness and the unique component therefore give an integral domain. Its character has one denominator per variable and one numerator per relation. This gives exactly the boxed expression.

To check the proposed algebra injects into the physical one, the nonnegative modes of the block diagonal flavour currents act on these jets by ordinary truncated changes of flavour frame. For a matrix generator $T$, mode $j$ acts by $z^j T$ on the appropriate block, with the dual action on the other type. The central pairing with an off-diagonal current is zero. All resulting fields remain mutually regular, so the action obeys the product rule. These infinitesimal actions exponentiate at each finite truncation to two independent invertible flavour changes, say $g(z),l(z)$, acting by
$$
 M(z)\longmapsto g(z)M(z)l(z)^{-1},\quad
 b(z)\longmapsto \det(g(z))b(z),\quad
 \widetilde b(z)\longmapsto \det(l(z))^{-1}\widetilde b(z).
$$
The two block traces are allowed because the flavour algebra includes the baryon current. These changes act transitively on jets with $\det M(0)\ne0$. Starting at identity matrices and unit determinants, first choose $l$ with the prescribed determinant and then take $g=M l$. For larger ranks only the meson condition remains.

Any physical relation is invariant as a member of the ideal of relations. After every flavour change take the component of derivative degree zero. It must vanish on the Higgs point with unit meson, realized by the two disjoint quark blocks supported on the same $N$ colours. The colour moment map vanishes there. Thus the relation vanishes on the dense orbit and hence in the displayed jet domain. Equality of characters now proves surjectivity at each charge. In particular all current expressions on the larger side are accounted for without assuming a presentation of the full Schur algebra.

## All neutral states in this sector

Keep total baryon number zero, equivalently equal total degrees in $x,y$. Denote the product $x_*y_*$ by $D$. The neutral character divided by the meson character is
$$
 (D;q)_\infty\sum_{\substack{a\ge0\\\text{equal baryon powers}}}
          \frac{D^a}{(q;q)_a^2}
 =\sum_{\substack{a\ge0\\\text{square sizes}}}
          \frac{D^a q^{a^2}}{(q;q)_a^2}.
$$
To check this multiply the last series by $1/(D;q)_\infty$ and compare degree $d$ in $D$. After multiplying by $(q;q)_d$, both sides enumerate partitions with at most $d$ rows. Splitting off the largest square of size $a$ leaves a partition with at most $a$ rows to its right and one inside the $(d-a)$ by $a$ rectangle below. This gives the stated equality. Remove the $a=0$ term and multiply back by the meson character to obtain the neutral fortuitous series.

The coefficient of $D$ in the excess factor is $q/(1-q)^2$. In particular the first neutral extra state is one derivative above the first determinant, despite its zero baryon number. The first term at power $D^a$ in this factor costs $a^2$ derivatives. These are multiplicities relative to the meson character. They do not count independent algebra generators.
