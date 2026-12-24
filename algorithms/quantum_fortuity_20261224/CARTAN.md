# A fortuitous class visible on completely diagonal fields

[Definition](RANK.md) · [A different scalar dependence](THRESHOLD.md) · [Integer calculation](visible.py) · [Checks](receipt.txt)

In $SU(3)$ the first extra singlet $X_7$ has
$$
 (E;R_1,R_2,R_3;J_L,J_R)=(21/2;5/2,5/2,5/2;3/2,0),
 \qquad j=24,\qquad C=-1 .
$$
Here $C$ denotes minus transpose on the adjoint letters. Use the regular marked image $M$ in the state module $H_{\rm fr}$ with loop torsion removed. For the completed representative below and the usual $p=\operatorname{Tr}(x_1^2)/2,\ q=\operatorname{Tr}(x_1^3)/3$,
$$
 \begin{aligned}
 \hbar^n X_7&\notin M &&(n=0,1,2,\ldots),\\
 p\star X_7,\ q\star X_7&\in M\setminus\{0\},\\
 \operatorname{Ann}_{\mathbb C[[\hbar]][p,q]}(X_7+M)&=(p,q).
 \end{aligned}
$$
The last line means that exactly the scalar polynomials without a constant term send the class into the regular marked span. The conclusion also holds in the Laurent quotient. This is a failure of extension at fixed charge. One scalar insertion changes the charge and can remove that failure.

[Li, Liu and Chang, §2.3.1, Tables 2.2–2.3](https://arxiv.org/abs/2611.24160) already give the threshold and its classical Cartan visibility. The stable singlet at the same charge occurs in [Kim, Lee, Lee and Song](https://arxiv.org/abs/2610.20340). Its vanishing on commuting matrices is explained in [Kibe, van Leuven and Mathieson, §§6–7](https://arxiv.org/abs/2610.22332). See also [their §§2–3 on quantum Cartan restriction](https://arxiv.org/abs/2612.11948) for rational multi-gravitons and the distinction between monotonicity and Cartan visibility. Here we exhibit a linear functional on the abelian jets that survives loop division and compute the exact scalar annihilator of the quotient class.

## A two-coefficient test

Use the [corrected restriction](../centralizer_20261222/RANK.md) to the Cartan, retaining both abelian directions. The target differential vanishes. Every completed trace and every marked product of traces becomes its ordinary abelian expression. Thus any linear functional on diagonal polynomials which kills those expressions detects an obstruction even after Laurent division.

Use the [published level-30 polynomial](../su3_generator_20261124/certificate/generator.json.gz) in the [ordered divided letters](../su3_primary_20261220/parent.py), with its original coefficients. Apply the [Taylor lowering](../su_windows_20261220/PROOF.md#taylor-lowering) removing flavour one, with coefficient equal to the slot degree minus one. The result at $(2,0,0;4,4)_7$ is closed. It has no second or third flavour for any positive fan. In this note the three flavour counts precede the two dotted counts, with the letter count as subscript.

Next use the [reverse shears](../so7_sp3_window_20261221/MOMENTS.md) replacing a dot by a flavour. In order, use
$$
 +\to2,\quad -\to2,\quad +\to3,\quad -\to3 .
$$
Each shear acts on quantum cohomology, with the displayed linear substitution as its constant term. The result is a completed $X_7$ at $(2,2,2;2,2)_7$. Its constant term is exactly the 88,204-term lowered input of the [radial calculation](../su3_primary_20261220/RADIAL.md). The initial polynomial may contain stable contributions. The functional below kills every such contribution.

On restriction to the diagonal, retain $(2,2,2;2,2)_7$. Apply the **linear** return substitutions in order $3\to-,3\to+,2\to-,2\to+$. They preserve the abelian protected span. On a divided jet the return coefficient is the new dotted count, with the right-removal sign and the odd Leibniz rule. The forward and reverse signs here are those of [parent.py](../su3_primary_20261220/parent.py). The return only acts on the abelian output.

For each divided jet use diagonal entries $(t+a,t-a,-2t)$. Write $t_X,a_X$ for the components of the first scalar and $t_{uv},a_{uv}$ for the odd ghost jets of dotted orders $u,v$. Read the difference of the coefficients of these monomials, with the odd factors kept in the printed order,
$$
 \begin{aligned}
 &t_X a_X\,a_{01}a_{02}t_{10}a_{11}t_{20},\\
 &a_X^2\,t_{01}t_{02}a_{10}t_{11}a_{20}.
 \end{aligned}
$$

At this return weight the Cartan values of all protected recipes of length seven are spanned by products of lengths $2,2,3$. This follows by Cayley–Hamilton on the common even polarized field, followed by translations. On a single factor before translation the available slots are $x_1$ and the first two dotted ghosts. Neither odd species can repeat on an abelian line. Allow the odd translation once and all divided-jet derivatives through the required orders, distributing them also among factors. For a trace of length $Y$ with $v$ entries in the $a$ direction the colour sum is $1+(-1)^v+\mathbf1_{v=0}(-2)^Y$.

Of 67 nonzero product columns, 63 give $(0,0)$ on these two monomials. The remaining four have equal pairs with values $-96,192,96,-192$ in the enumerated spanning list. Their difference is always zero. The returned $X_7$ instead gives at order zero
$$
 -\frac{716800}{9}-\left(-\frac{102400}{9}\right)=-\frac{204800}{3}.
$$
This unit in the power series ring proves the first assertion. It even rules out a relation in the image of the marked span on the Cartan alone. The test never divides a physical operator by a scalar or assumes that restriction to the Cartan is injective.

[visible.py](visible.py) computes the 4,444 terms of the diagonal polynomial in two orders. One uses the full lowered trace polynomial. The other restricts the 5,893 terms after the first lowering, then substitutes directly on diagonal jets. Before the four shears it also computes the ranks with this latter input appended. They are $28\to29$ both in the displayed coordinates and in the two independent diagonal entries with the last entry minus their sum. The certificates use integer rank and restore the common denominator $2687385600$.

At the **same** physical charge and sign the $Y=9$ transposed diagram $(4,4,4)$ gives a [stable line with no diagonal cochains](../su3_window_20261221/RANKS.md). Take its marked lift using a constant combination of ordinary trace recipes. Its Cartan restriction vanishes at every order. Thus even at this one charge, vanishing on commuting fields gives the wrong criterion in both directions.

## The potentially dangerous second-order channel

The first scalar quadratic shifts the level to 28. Write $s$ for the common dotted count. Across all lengths the charges allow precisely
$$
 (6-s,4-s,4-s;s,s)_{11-s},\qquad 0\le s\le4.
$$
The leading product is at $s=2$. In the [full quotient](../su_quantum_20261221/su3-quotient.csv.gz) only $s=4$ has any outside direction, one copy at $(2,0,0;4,4)_7$. Thus a second-order contribution cannot be discarded on charge grounds.

There are no state pairs or positive product orders through 30 by the [full signed and product calculation](../su_quantum_20261221/FIRST.md). The regular quotient in these degrees is free with classical reduction given by the quotient by stable classes. The sole outside line at the level-28 charge is detected by the first lowering above, with coefficient difference $-2560/9$ before the shears. The four successive reverse shears send that line to the detected line at 24. They act injectively in composition on the rank-one quotient at this charge, since the reduction has nonzero image. Equivalently one may use the [reverse-kernel criterion](../su_quantum_20261221/SATURATION.md#which-relations-can-add-a-direction).

Each reverse shear kills $p$, is a derivation on cohomology and sends $X_7$ to a level-23 class, where the whole space is marked. Therefore $p\star X_7$ is killed in the quotient by the first shear. Its possible remainder vanishes by the preceding test. For $q\star X_7$ the charges are $(7-s,4-s,4-s;s,s)_{12-s}$. The complete quotient is zero there. Multiplication by either scalar is injective on the algebra of diagonal jets since they are nonzero polynomials in even variables and the odd jet algebra is a free exterior factor. Both products are therefore nonzero. This proves the annihilator statement. Flavour covariance of the unique extra singlet also gives the same absorption by every polarization of these two traces.

## Physical distinction

Write $\rho$ for corrected restriction to all abelian jets. Over the Laurent field use $H$ for the surviving cohomology and $M$ for the extended marked image just in this display. There is an exact sequence
$$
 0\longrightarrow\frac{\ker\rho}{M\cap\ker\rho}
 \longrightarrow\frac{H}{M}
 \longrightarrow\frac{\rho(H)}{\rho(M)}
 \longrightarrow0 .
$$
The singlet maps nontrivially to the last term. Its abelian polynomial exists at separated eigenvalues. Expressing it in protected polynomials requires division by a scalar there. In the [undotted projection at level 30](THRESHOLD.md) the extra class vanishes on the diagonal and has a nonzero coefficient on a coincident two-colour block. The projection qualification is essential. The argument does not assign that class to the first term of this sequence at every loop order. Both effects are consistent with [localization at a regular scalar](../so_sp_product_map_20261221/LOCALIZATION.md).
