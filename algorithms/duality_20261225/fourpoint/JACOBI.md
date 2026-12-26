# Reconstruction from rotation poles

[Formulas](STRINGS.md) · [Folding](TWINE.md) · [Five-dimensional derivation](BLOWUP.md) · [Checks](strings.py)

There is an independent uniqueness argument for (37)–(39). It assumes the two **values** and reconstructs the two **derivatives**. It uses no blowup equation, Coulomb pole positions, instanton coefficient or spin bound as a function of the degree. For $A,D,E$ it uses one cusp. For $B,C,F,G$ the additional condition at a second cusp is essential to this argument.

## Inputs

Use [Duan and Nahmgoong, (2.4)–(2.5)](https://arxiv.org/abs/2009.03626) and [Duan, Lee, Nahmgoong and Wang, (2.17)–(2.21), (4.7)–(4.10), (4.18), (5.8)](https://arxiv.org/abs/2103.06044). The following are sufficient hypotheses on the charged traces. In particular we make no general existence claim for the Jacobi ansatz. The discrete-theta $(C_r)_\pi$ is excluded.

* Keep the perturbative term of [(34)](BLOWUP.md) and assume $H=1$ at both masses. At fixed positive instanton and electric degree use the refined particle expansion of the charged logarithm. Each single-cover contribution is a finite Laurent spin numerator symmetric in the integral mass degree divided by $[E][F]$. A cover of degree $d$ substitutes $(dE,dF,d\mu)$, multiplies both degrees by $d$ and divides by $d$.
* Write $z=(E,F,\mu)$ and use the squared lengths of [the root calculation](marginal.py), with long squared length $2N$. The weight-zero law in additive variables uses
$$
 I_\gamma(z)=EF\frac{|\gamma|^2}{2N}
            +(\mu^2-\epsilon_+^2)\frac{\rho\cdot\gamma}{N}.
$$
For a determinant-one integer matrix with rows $(a,b),(c,d)$ and $N\mid c$, set $j=c\tau+d$. Assume
$$
 \mathbb E_\gamma\left(\frac{a\tau+b}{j},\frac{z}{j}\right)
 =\exp\left(\frac{c I_\gamma(z)}{2\pi i j}\right)\mathbb E_\gamma(\tau,z).
 \tag{40}
$$
Here the arguments are logarithms of fugacities. Equivalently use the transformation of $\theta_1/\eta^3$ to fix the factors of $2\pi i$.
* Assume meromorphicity of the specialized derivatives in the rotations, with possible poles only on divisors where $E/(2\pi i)$ or $F/(2\pi i)$ lies in $\mathbb Q\tau+\mathbb Q$. Assume a common nonzero real period in each of the coordinates $E/(2\pi i), F/(2\pi i)$, an integer multiple of one. At either cusp used, Laurent principal parts at constant rational rotation coordinates can be read coefficientwise. For example a fixed finite theta denominator with holomorphic numerator and convergent Fourier expansions after clearing it suffices. This is the role of the denominator condition in (4.10).
* For $N>1$ require [the additional cusp condition](TWINE.md). It is stated in terms of the perturbative trace and regularity of higher coefficients. A sufficient particle interpretation is given there.

## Why the first cusp determines the real poles

Let $Z=e^\mu+e^{-\mu}$ and $Z_\pm=e^{\epsilon_\pm}+e^{-\epsilon_\pm}$. A mass-symmetric single-cover numerator is polynomial in $Z$ over the Laurent ring in $e^{E/2},e^{F/2}$. At positive instanton degree the charged instanton logarithm vanishes at both specializations. Induction on the degree removes all proper covers, since a scaled special mass is special for the scaled rotations. Thus the single-cover numerator is a multiple of
$$
 (Z-Z_+)(Z-Z_-).
$$
This divisibility works in the Laurent ring by monic division and the absence of zero divisors. At either mass differentiation supplies the other factor, up to a sign, as
$$
 Z_+-Z_-=[E][F].
$$
Every positive-degree coefficient of the specialized logarithmic derivative is therefore Laurent polynomial in the rotation half-fugacities, including every cover. Multiplication by the value $1$ or $D$ gives the same conclusion for the full derivative. In particular the principal parts at real torsion are exactly those at instanton degree zero. The two Fourier identities in [the proof](STRINGS.md#fourier-proof) have polynomial tails and precisely the same degree zero. This comparison uses only the elementary perturbative pairing in that proof.

## Modular transformation of the proposed answers

At the chosen mass write $I_\gamma=\kappa EF$. At $\epsilon_+$ the coefficient is $|\gamma|^2/(2N)$, and at $\epsilon_-$ it is $(|\rho-\gamma|^2-|\rho|^2)/(2N)$. For a term of (37) this is $m^2/n_\alpha$ and for (38) it is $m(m-c)/n_\alpha$, with $c$ there the coroot pairing. Hence every term has exactly the same mixed index. For a nome multiplier $n$ dividing $N$ one uses the integer matrix with rows $(a,nb),(c/n,d)$ acting on $n\tau$. The normalized theta law is
$$
 \vartheta(x/j;n(a\tau+b)/j)=
 j^{-1}\exp\left(\frac{c x^2}{4\pi i n j}\right)\vartheta(x;n\tau).
$$
Thus the quotient gains weight one and exponential $cxy/(2\pi i n j)$ in the exponent. The logarithmic derivative gains weight one and an additive $cx/(2\pi i n)$.

On the orbit, $\kappa=0$. To check the inhomogeneous term from differentiating (40), use
$$
 \sum_{\substack{\alpha>0\\m=-\langle\lambda,\alpha^\vee\rangle>0}}
 \frac{m}{n_\alpha}
 =-\frac{\lambda\cdot(\rho-\lambda)}{N}
 =\frac{\rho\cdot\gamma}{N}.
$$
Indeed the positive roots paired negatively with $\lambda=w_0\rho$ sum to $\rho-w_0\rho$. The additive term in (39) is exactly the derivative of the exponential multiplying the orbit value, since $2\epsilon_-=E-F$. The zero-charge derivative vanishes at both masses.

## Exhausting the torsion divisors

Subtract the proposed answer. The difference $f$ transforms homogeneously with weight one and index $\kappa EF$. Consider an $E$ divisor written as $E/(2\pi i)=r(c\tau+d)$ with $r$ rational and $(c,d)$ primitive. The case $r=0$ was already covered.

* When $N\mid c$, use $(c,d)$ as bottom row in (40). This takes the divisor to a real rational coordinate, where $f$ is regular.
* Otherwise $N$ is prime and $\gcd(c,Nd)=1$. Complete $(c,d)$ as the **top** row with bottom left divisible by $N$ using Bézout. The transformed coordinate is $r$ times the new modulus. In this frame put $t=-1/(N\tau)$ and multiply the rotation by $t$. The coordinate becomes $-r/N$, real at the other cusp. The extra hypothesis gives regularity.

The same argument applies to $F$. Neither the modular exponential nor the weight factor produces a pole. No divisorial poles remain, hence the difference is entire in the rotations. The second case really occurs, for example at $E=2\pi i\tau$ for a length with $n_\alpha=1$.

Finally take a common positive integer period $L$ in the divided coordinates. Apply the modular matrix with rows $(1,0),(N,1)$ and translate $E$ by $2\pi i L$ in the transformed frame. Equation (40) for the homogeneous difference gives
$$
 f(E+2\pi i L N\tau,F)=e^{-N L\kappa F} f(E,F).
$$
Every Fourier term $e^{pE/L}$ with integer $p$ would require $e^{2\pi i p N\tau}=e^{-N L\kappa F}$. For $\kappa\ne0$ this fails at generic $F$, forcing zero everywhere. For $\kappa=0$ it forces constancy in $E$ and then in $F$. The matrix $-1$ acts with weight one and simultaneous inversion, so this constant also vanishes.

This determines both derivatives at every electric degree. Dividing by $1$ or $D$ and subtracting the perturbative logarithmic derivative reverses the Fourier calculation and recovers the [charged instanton answer](BLOWUP.md#answer).
