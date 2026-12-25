# A reverse Taylor operation on the marked ring

[Product comparison](README.md) · [Classical and ordered kernels](../n4_d2_20261219/WARD.md) · [Direct test](shear.py)

Use the relative holomorphic theory and the QME, bracket and product hypotheses of the [pinned manuscript](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L2924-L2968). All coefficients are in its native conventions. We need a chain operation whose constant term replaces a dot by a flavour, which acts by derivations on product cohomology and kills every undotted protected row.

## The current and its first moment

Use the odd superfield $C$ and the given invariant form $\kappa$ in [A.13–A.17](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L4920-L4953). For the first flavour take the quadratic Hamiltonian
$$
J=\frac12\int d^3\theta\,\kappa(C,\partial_{\theta_1} C).
$$
Here the odd derivative is left. The second argument lacks $\theta_1$, so the first must supply it. Integrating that variable gives the coefficient of $\theta_2\theta_3$ in $\kappa(\partial_{\theta_1} C,\partial_{\theta_1} C)/2$. This is a translated single graviton. In components it pairs $\gamma^1$ with $b/(ig)$ and $\beta_3$ with $\beta_2$, in that order. In particular it contains no constant ghost. The classical split gives an invariant trace of a commutator. At positive order the [coincident odd differences](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L4281-L4294) kill the entire row before coefficient extraction. Thus $\mathbf QJ=0$.

Take an independent free even field $a$ of the manuscript's auxiliary pair, with its conjugate absent throughout. Put $X=aJ$ and root the dressed bracket $\{X,A\}_{\mathcal I}$ at $A$. The differential ignores the spectator, so $\mathbf QX=0$. Take the coefficient of $\partial_{+\dot+}a$, with all other spectator jets set to zero. The two-insertion identity gives an odd chain operation anticommuting with $\mathbf Q$. For the other dot take $\partial_{+\dot-}a$.

At tree order the contraction differentiates the two equal slots of the quadratic, cancelling the half. For instance the contraction on $ig\,c$ gives $\gamma^1$, on $\gamma^2$ it gives $\beta_3$, and on $\beta_1$ it gives $-b/(ig)$. Moving the odd operation through the exterior variables gives $\partial_{\theta_1}C$. At a displaced jet the spectator is evaluated at that jet's position. Its first moment therefore gives $z^+\partial_{\theta_1}C$ on the generating series. Equivalently, $p$ choices of a plus derivative out of $p>0$ change $1/p!$ into $1/(p-1)!$. This is exactly the constant term $\bar P_0$ of the [reverse operation](../n4_d2_20261219/WARD.md#the-line-integral), in the corresponding flavour. Cyclic rotation gives either other flavour.

All bracket and homotopy calculations here preserve the relative complex. They are invariant in colour. At positive loop number every Laman vertex has degree at least two by deleting it from the edge count. A cubic vertex with a surviving field has degree two. Without a derivative on the survivor the two series resistances enter the currents only through their sum. Varying one against the other at fixed sum gives a nonzero kernel of the normalized current map. The top current form therefore vanishes, also with any polynomial insertion in the edge currents. Every such survivor carries a positive dotted derivative. Other uncontracted fields are already relative. At tree level the only constant ghost in the differential acts by the simultaneous colour action, zero on invariants.

## The marked edge

First keep all jets of $a$. For the marked product use a different free pair $(a_1,b_{\mathrm{aux},1})$ with parities $(0,1)$. Apply the [twisted Jacobi identity](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L3050-L3118) to $X$, $Aa_1$, $b_{\mathrm{aux},1}B$ with $A,B$ closed, then set the jets of this second pair to zero. Only its unique contraction survives. In a bracket with $X$ the other insertion is the root, so its unused auxiliary factor has zero displacement. With $\delta A=\{X,A\}_{\mathcal I}$ the two inner results are $(\delta A)a_1$ and $-b_{\mathrm{aux},1}\delta B$. Since $|X|=0$, the Jacobi sign on the latter channel is $(-1)^{|A|+1}$. The two minus signs give
$$
[\delta(A\star B)]
=[(\delta A)\star B]+(-1)^{|A|}[A\star(\delta B)] .
$$
Brackets in square brackets denote $\mathbf Q$-classes.

There is a possible derivative on $a$ at the left input of the outer product. For every polynomial $f$ in its jets the strict unit proof gives $f\star A=fA=A\star f$. The only incident edge at the vertex carrying $f$ is the mark. At positive loop order removing that vertex violates the Laman bound. Hence associativity in the extended cohomology gives
$$
[(fA)\star B]=[(f\star A)\star B]=[f\star(A\star B)]=[f(A\star B)] .
$$
The spectator algebra is a polynomial tensor factor with zero differential. Taking the coefficient of one first derivative of $a$ **after this equality** proves the derivation rule on cohomology for the selected moment.

## Action on protected generators

Take any undotted component of a translated symmetric single trace. At order $n>0$ there are $n$ cubic vertices, the current and the root, and $2n+1$ edges. Both current fields are used. If the root valence is $b$, simplicity gives $b\le n+1$. The number of cubic survivors is
$$
3n-(4n+2-2-b)=b-n\le1 .
$$
The root itself has zero displacement. By the [graph rule](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L3126-L3161) the current integral is homogeneous of total dotted degree $2n$ on undotted inputs and invariant under the dotted $SL_2$. Only the two independent momenta at $a$ and the possible cubic survivor can occur. Every invariant is a polynomial in their determinant, as is seen by taking the two vectors to the standard pair with the same determinant on the open set of independent pairs. Hence the homogeneous term needs $n$ derivatives on $a$. The chosen moment is zero for $n\ge2$. At $n=1$ the triangle contracts two slots of the root against an antisymmetric colour bracket. Their invariant colour tensor is symmetric, also after translation. That contraction vanishes. At $n=0$ there is no dot to remove. The derivation thus kills every undotted product class.

## No second-order diagonal remainder

Use the third flavour. On divided letters denote the classical reverse operations for the two dots by $R_+,R_-$. The forward returns $F_+,F_-$ use the [ordered return signs](../sp4_product_20261221/direct.py). Write $p_i$ for the dotted degree in direction $i$ and $S$ for the flavour subset. A reverse operation with $p_i>0$ and $3\notin S$ inserts the last flavour and deletes a dot with coefficient one. A forward return with $3\in S$ removes it and adds a dot with coefficient $-(p_i+1)$. Invalid moves are zero. Both use the odd Leibniz sign.

Let $N_3,N_+,N_-$ count the indicated slots. On one letter, the two orders of $R_i,F_i$ give respectively $-(p_i+1)$ when $3\in S$ and $-p_i$ otherwise. For different dots their sum is minus the operation transferring the dot without changing the flavour. Thus
$$
\{R_i,F_i\}=-(N_3+N_i),\qquad
\{R_+,F_-\}=-E_{-,+},
$$
where $E_{-,+}$ transfers a plus to a minus dot with divided coefficient $p_-+1$ when the plus dot exists. These even identities extend to products by cancellation of the cross terms.

For any diagonal polynomial $v$ of third flavour count one and dotted singlet degree $(2,2)$, $F_+F_-v=E_{-,+}v=0$. Hence
$$
\begin{aligned}
0=R_+F_+F_-v&=-2F_-v+F_+F_-R_+v,\\
6v&=-R_-F_+F_-R_+v-2F_-R_-v .
\end{aligned}
$$
In particular the two reverse operations have zero common kernel. [shear.py](shear.py) checks the last equality over the integers on the full 129 and 441 diagonal columns at ranks three and four. Each reverse image separately has full rank modulo $1000003$.

Suppose a closed undotted relation has been reduced by a quantum boundary to order at least two. Divide by $\hbar^2$ in cochains. The moment of the resulting cycle is a boundary after Laurent extension, by the derivation calculation. Its classical restriction is zero. Indeed the leading coefficient of any Laurent boundary regular in the cochains is either a classical boundary or an incoming page image, by taking the lowest term of a Laurent primitive and cancelling all negative powers. Both vanish on the Cartan by the [image theorem](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). The constant moment commutes with this restriction. The displayed identity forces the diagonal symbol of the divided cycle itself to vanish. This argument needs no choice of product contact term and allows incoming images in the sectors reached by the moment.
