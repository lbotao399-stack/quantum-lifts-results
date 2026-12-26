# Two mass derivatives at every electric and instanton charge

[Question](../STRING_TEST.md) · [Blowup derivation](BLOWUP.md) · [Independent Jacobi argument](JACOBI.md) · [Dynkin subdiagrams](SUBSETS.md) · [Program](strings.py) · [Output](strings.txt)

Use the [finite-circle variables](BLOWUP.md#inputs-and-mass-conventions). Put $\epsilon_\pm=(E\pm F)/2$ for the half-sum and half-difference of the two rotations. Restore the perturbative factor and expand in positive simple-root fugacities,
$$
 Z_{\rm pert} H
   =\sum_{\substack{\gamma\ge0\\\text{electric charges}}}
        \mathbb E_\gamma(\tau,E,F,\mu)e^{-\gamma\cdot u},
 \qquad Q=e^{2\pi i\tau},\qquad \mathbb E_0=1 .
$$
Thus the two responses are **derivatives of the elliptic genera**, with the entire neutral factor removed as in [Duan, Lee, Nahmgoong and Wang, (2.12)–(2.15)](https://arxiv.org/abs/2103.06044). The identification with six-dimensional string traces is a physical input. All results below follow algebraically from the two mass responses of the charged instanton factor. They also follow under the [alternative assumptions](JACOBI.md).

Let $N$ be the ratio of squared root lengths, one in the simply laced case, and $n_\alpha$ the long squared length divided by the squared length of the root $\alpha$. Use the odd theta function with derivative one at zero and its Kronecker quotient,
$$
 \vartheta(x;\tau)=[x]\prod_{j\ge1}
 \frac{(1-Q^j e^x)(1-Q^j e^{-x})}{(1-Q^j)^2},
 \qquad [x]=2\sinh(x/2),
$$
$$
 K(x,y;\tau)=\frac{\vartheta(x+y;\tau)}
 {\vartheta(x;\tau)\vartheta(y;\tau)},\qquad
 J(x;\tau)=\partial_x\log\vartheta(x;\tau).
$$

## The formulas

At $\mu=\epsilon_+$ only the vacuum has nonzero value. For a positive root $\alpha$ and integer $m>0$,
$$
 \left.\partial_\mu\mathbb E_{m\alpha}\right|_{\epsilon_+}
 =K(mE,mF;n_\alpha\tau).
 \tag{37}
$$
All other derivatives vanish.

At $\mu=\epsilon_-$ put $\lambda=\rho-\gamma$, with $\rho$ half the positive-root sum. Denote the sign of a Weyl element $w$ by $\epsilon_w$. The value is $\epsilon_w$ when $\lambda=w\rho$ and zero otherwise. Off this orbit the answer is
$$
 \left.\partial_\mu\mathbb E_\gamma\right|_{\epsilon_-}
 =
 \sum_{\substack{w,\ \alpha>0,\ m>0\\\lambda=w\rho-m\alpha}}
 \epsilon_w K((m-c)E,mF;n_\alpha\tau),
 \qquad c=\langle w\rho,\alpha^\vee\rangle .
 \tag{38}
$$
On the orbit, with $\lambda=w_0\rho$, it is
$$
 \epsilon_{w_0}\!
 \sum_{\substack{\alpha>0\\m=-\langle\lambda,\alpha^\vee\rangle>0}}
 \big[J(mE;n_\alpha\tau)-J(mF;n_\alpha\tau)\big].
 \tag{39}
$$
Here $w_0$ labels the orbit point and need not be the longest element. The sum at zero electric charge is empty. At fixed rank the support is contained in a finite union of rays and points. This bound concerns a derivative of a signed trace. It does not imply absence of states elsewhere.

## Fourier proof

Write $J_0(x)=\tfrac12\coth(x/2)$. The Fourier formulas in these additive variables are
$$
 K(x,y;\tau)=J_0(x)+J_0(y)
 +\sum_{\substack{p,q>0\\\text{Fourier pairs}}}
 Q^{pq}(e^{-px-qy}-e^{px+qy}),
$$
$$
 J(x;\tau)=J_0(x)
 +\sum_{\substack{p,q>0\\\text{Fourier pairs}}}Q^{pq}(e^{-px}-e^{px}).
$$
For the first, on $|Q|<|e^x|<1$ expand the theta quotient in $e^x$. Moving the contour out by $Q^{-1}$ and using $K(x+2\pi i\tau,y)=e^{-y}K(x,y)$ crosses the pole at one with additive residue one. The coefficient of $e^{px}$ is $-1/(1-Q^p e^y)$ for each integer $p$. Expanding the two tails proves the formula, initially in the product annulus and then by continuation. Taking the finite part at $y=0$ gives the second formula.

At the two specializations the perturbative single-particle coefficient in [(34)](BLOWUP.md) is respectively zero and $-1$. Thus the two values of the full charged series are $1$ and
$$
 D(u)=e^{-\rho\cdot u}R(u)
 =\prod_{\alpha>0}(1-e^{-\alpha\cdot u})
 =\sum_{w\in W}\epsilon_w e^{-(\rho-w\rho)\cdot u},
$$
where $W$ is the Weyl group. The perturbative **logarithmic** derivatives at $m\alpha$ are $J_0(mF)+J_0(mE)$ and $J_0(mF)-J_0(mE)$. At the first mass, the positive and negative roots in the instanton answer give the two Fourier tails of (37).

At the second mass multiply [(35)](BLOWUP.md#answer) by $D(u)$. For each positive root the $m>0$ terms at $Q^{n_\alpha pq}$ are
$$
 \epsilon_w \left(
 e^{-(m-c)pE-mqF}-e^{(m-c)pE+mqF}\right)
 e^{-(\rho-w\rho+m\alpha)\cdot u}.
$$
The second exponential in parentheses uses the negative root expanded in the same chamber. Here $|\lambda|^2-|\rho|^2=|\alpha|^2m(m-c)$. Equality of norms for such a term occurs exactly at $m=c$, when $\lambda=s_\alpha w\rho$ for the root reflection $s_\alpha$.

Off the orbit, to match the perturbative terms of (38) it remains to show that the signed sum of
$$
 J_0((m-c)E)+J_0(mE)
$$
vanishes. For $m>c$ pair $(w,\alpha,m)$ with $(s_\alpha w,\alpha,m-c)$. The arguments exchange and the sign changes. For $m<c$, $\lambda$ is singular. Indeed every regular integral weight is conjugate to $\rho$ plus a dominant weight, of norm at least $|\rho|$. Fix a reflection $r$ preserving $\lambda$. When $r\alpha>0$ pair with $(rw,r\alpha,m)$. Otherwise pair with $(rs_\alpha w,-r\alpha,c-m)$. The latter has the same sign and $c$, and exchanges and negates the arguments. Both rules are involutions, with zero summand at a fixed point. This proves (38).

On the orbit, $m=c$ gives the terms in $F$ in (39) and the perturbative logarithmic derivative gives both constant terms. The $m=0$ term of (35) and its chamber subtraction give, after dividing by $\epsilon_{w_0}$,
$$
 \sum_{\alpha>0}
 \left(e^{pE\langle\lambda,\alpha^\vee\rangle}
       -e^{pE\langle\rho,\alpha^\vee\rangle}\right)
 =
 \sum_{\substack{\alpha>0\\m=-\langle\lambda,\alpha^\vee\rangle>0}}
 (e^{-mpE}-e^{mpE}).
$$
The sums here use the positive roots of one length at a time. The equality follows by applying $w_0^{-1}$ to the roots and taking absolute values of the pairings. This is precisely the missing $E$ tail. In particular dropping the neutral subtraction would give an incorrect orbit formula.
