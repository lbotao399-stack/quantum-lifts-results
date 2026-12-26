# What a pair of lines measures

[Main result](README.md) · [Question](../SCREENING_TEST.md) · [Three insertions](CUBIC.md) · [Fixed-point check](FIXED.md)

Use the magnetic root coordinate $s$ and odd functions $f,g$ in [the Fourier calculation](FOURIER.md). A subscript $j$ on $W,T$ denotes $\cosh(j\pi s)$ and the average of the shifts by $\pm ij$, respectively. Thus $W_0=T_0=1$, and the unsubscripted operators have $j=1$. For any polynomial $P$ define the integrated difference
$$
 E_P(f,g)=M_{P(W)}(\widehat f,\check g)-M_{P(T)}(f,g).
$$
Extend $M$ by linearity. Denote the difference for $W_j,T_j$ by $E_j$. Equation (3) gives $E_0=0$ and
$$
 E_1(f,g)=\int_{\mathbb R} H(z) f(z+i/2)g(z-i/2)\,dz,
 \qquad H(z)=\pi^2/\cosh^2(\pi z).
$$

## Composition at one insertion

For any two polynomials $P,R$,
$$
 E_{P R}(f,g)= E_P(R(T)f,g)+ E_R(f,P(T)g).
 \tag{8}
$$
To see this, expand the right side. The electric terms with the response falling on $R(T)f$ or $P(T)g$, and the corresponding magnetic terms, give $E_0(R(T)f,P(T)g)=0$. Here the Fourier transform intertwines $T$ with $W$ on the test space. In the remaining terms use symmetry of the bare operators on entire Gaussians and multiply the polynomials. This argument never shifts a meromorphic pole response across a pole.

In particular for $P(W)=W^l$, a product of $l$ copies, the result is the sum of $E_1(T^j f,T^{l-1-j}g)$ over the $l$ possible insertion positions $j=0,\ldots,l-1$. It is a prescription with the one-loop equator evaluated at one step and all other shifts on entire factors. It applies also with spectator shifts in the perpendicular coordinates. The identity for an arbitrary frequency follows from $W_{j+1}=2W W_j-W_{j-1}$.

## The first screening term

Put $F_j(z)=f(z+ij/2)g(z-ij/2)$ and $K(z)=-\pi^2/\sinh^2(\pi z)$. Equation (8) gives
$$
 \begin{aligned}
 E_2(f,g)
 &=2\big[E_1(T f,g)+E_1(f,Tg)\big]\\
 &=\left(\int_{\mathbb R+i/2}+\int_{\mathbb R-i/2}\right)
              K(z)[F_2(z)+F_0(z)]\,dz\\
 &=2\operatorname{Fp}\int_{\mathbb R}K(z)[F_2(z)+F_0(z)]\,dz .
 \end{aligned}
$$
Each line is oriented towards increasing real part. The finite part is the average of the two boundary values. The two residues at zero enter with opposite signs. The $F_2$ term gives the unscreened determinant. **The $F_0$ term is compulsory even at fixed spectator charge.**

In $M_{T_2}$ put the two shifted arguments at $z+i,z-i$. The integral containing $Lf$ then starts on $\mathbb R-i$, the one containing $Lg$ on $\mathbb R+i$. At zero both residues equal
$$
 f(i)g'(i)-f'(i)g(i)
$$
by [the first pole](ROOT.md#poles-and-convergence). Their finite parts add with no further residue. The two double coefficients together are $2 F_2(0)$ and the double coefficient of $2 K F_2$ is $-2F_2(0)$. The simple coefficient of the sum vanishes too. The screened product $K F_0$ is regular by oddness. Consequently the final expression is an ordinary convergent integral after combining terms.

## From one root to a weight system

For a fixed perpendicular component of a magnetic charge $v$ let $n=\alpha\cdot v\ge0$. Let $m_v$ be the number of copies of this charge in the zero-mass sum of shifts. Reflection gives the same multiplicity at $-n$ with the same perpendicular component. When every root pairing has magnitude at most two, the total coefficient multiplying the equatorial kernel per charge and positive root is

| $n$ | Total coefficient | Kernel |
|---:|---:|---|
| 0 | $4m_{v+\alpha^\vee}$ | $K$ |
| 1 | $m_v$ | $H$ |
| 2 | $2m_v$ | $K$ |

Here $\alpha^\vee=2\alpha/|\alpha|^2$ in the magnetic Cartan and absent weights have zero multiplicity. In the first row the two reflected weights with pairing $\pm2$ each contribute two. In particular a zero shift can carry a nonzero response. When a nonzero pairing has magnitude two the pole cancellation above takes place root by root. At pairing zero the unshifted discriminants cancel the would-be pole of $K$.

For the product of any two minuscule orbits the same coefficient can be counted by listing ordered paths $b_1+b_2=v$. Each step contributes $|\alpha\cdot b_j|$. At $n=0$ only opposite nonzero steps count, and reflecting the negative step bijects each of the two orders with paths for $v+\alpha^\vee$. This gives $4m_{v+\alpha^\vee}$ independently of (8). The [fixed-point calculation](FIXED.md) compares this rule to explicit magnetic screening rather than imposing it by duality.

## Which representation is tested?

At zero mass keep the weight multiplicities of the resolved product. For instance the defining line of $SU(N)$ times its conjugate has $N$ zero weights and one copy of each root. The adjoint has $N-1$ zero weights. For its response subtract the singlet from the **unnormalized** vacuum and line numerators before taking the logarithmic derivative. The zero-weight response per root remains four times $K$. Dividing an unscreened answer by the dimension of a representation cannot restore those terms.

More generally the formulas apply linearly to formal differences of resolved insertions. Identifying such a difference with a specific irreducible ultraviolet singular defect requires a choice of extension at coincident monopoles. The two-line calculation needs no such identification.
