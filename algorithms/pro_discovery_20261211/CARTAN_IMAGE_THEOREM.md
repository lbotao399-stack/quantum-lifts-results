# Cartan restriction of perturbative supercharge images

At fixed finite rank in undeformed four-dimensional $\mathcal N=4$ SYM, let $E_1=H(Q_0)$ be the classical cohomology and $d_r$ the order-$r$ supercharge obstruction, with $E_{r+1}=H(E_r,d_r)$. Write $\rho_C$ for evaluation of the leading representative with every letter in the Cartan subalgebra. In the multi-trace sectors of $SU(n+1)$, $SO(2n+1)$, $USp(2n)$ and $SO(2n)$, this evaluation descends to every perturbative page and

$$
\rho_C(d_r[F])=0 \qquad (r\geq 1).
$$

**Proof.** Take a classical cocycle $F$ representing an element of $E_r$. Write $\Delta$ for the characteristic-polynomial discriminant of the undifferentiated scalar $\Phi=\phi^1(0)$. At this rank there are an integer $k\geq 0$, a polynomial in multi-gravitons $G$ and a polynomial multi-trace $H$ such that

$$
\Delta^k F=G+Q_0H.
$$

This identity holds also when $F$ has nonzero Cartan restriction. The exponent may depend on $F$. Both $G$ and $\Delta$ are polynomials in gravitons. Replacing each product by the quantum product gives closed completions with those leading terms. Classical restriction kills $Q_0$-boundaries, since the classical letter variations are graded commutators. [Kibe, van Leuven and Mathieson, v3, §6.2, equations (98), (109)–(112)](https://arxiv.org/html/2610.22332v3#S6.SS2) · [Closed completions of multi-gravitons](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex#L4703)

Suppose Cartan evaluation is defined on $E_r$, as it is on $E_1$. The product on $E_r$ multiplies leading terms, and $d_r$ is its derivation. The two sides of $[\Delta]^k[F]=[G]$ agree first on $E_1$ and hence on each successive page reached by $F$. A closed completion has zero outgoing differential wherever its leading class is defined. Since $\Delta$ is even, on $E_r$ this gives

$$
[\Delta]^k d_r[F]=d_r\big([\Delta]^k[F]\big)=d_r[G]=0,
\qquad
\rho_C(\Delta)^k\,\rho_C(d_r[F])=0.
$$

On Cartan-valued jets the algebra is polynomial in the even variables with exterior generators for the odd ones. Each exterior monomial has its own polynomial coefficient. The nonzero polynomial $\rho_C(\Delta)$ acts injectively on each coefficient, also after restricting to Weyl invariants. Thus $\rho_C(d_r[F])=0$. Restriction on $\ker d_r$ descends through the quotient by $\operatorname{im}d_r$ to $E_{r+1}$. Induction proves the assertion at every finite order. The argument uses the quantum master equation through the product theorem. [Page product and derivation](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex#L3495)

In the trace sectors, the same calculation identifies the entire Cartan kernel on $E_r$. If $\rho_C(F)=0$, the classical identity has $G=0$ and $[\Delta]^k[F]=0$ already on $E_1$. Conversely, if $[\Delta]^k[F]=0$ on $E_r$, injectivity on Cartan polynomials gives $\rho_C(F)=0$. In particular all differentials vanish after inverting $[\Delta]$. A Cartan-visible class can still have a nonzero *outgoing* differential before this inversion. [Classical identity for zero Cartan restriction, equation (111)](https://arxiv.org/html/2610.22332v3#S6.SS2)


## Immutable provenance

This is the complete general trace-sector section, copied without alteration from `algorithms/perturbative_cartan_targets.md` at commit `c778cd7c3ceb72ad8082d791b2aee5f0df082164`. All hypotheses and primary references above remain mandatory. The later group-specific applications are not inputs to this generic engine.
