# Nonlinear scalar substitutions in the full cut equations

[Mixed eighth differential](MIXED_EIGHT.md) · [Trace equations](../orthogonal_descent_20261219/RESOLVENT.md#the-equations-and-multiplication-by-spectators) · [First variation](../orthogonal_descent_20261219/NINTH.md#root-calculation-for-these-substitutions)

Take three independent combinations $x,y,z$ of the scalar columns of the pencil. Use $L,M$ for the two first ghost jets. In the stable ordered equations the substitution
$$
 x\longmapsto x+G y^n,\qquad y\longmapsto y,\qquad z\longmapsto z
$$
is allowed to all orders. Here $G$ is a marker times a word in $L,M$, of even total parity, and $n$ plus the number of gauginos is odd. Project the path by skew reversal before making the exact gaugino exchanges. These exchanges identify the projected path with the displayed one. Keep the determinant of the **original** linear frame in the cut multiplier.

## Check on a commutator

The split part of the cut on arcs $A,B$ can be read in the graded tensor product of the two traces. Attach the original insertion to the second trace and insert
$$
 (L_1-L_2)(M_1-M_2).
$$
Here the subscripts label the two traces. Expansion gives the three rows of the [cut table](../orthogonal_descent_20261219/RESOLVENT.md#the-equations-and-multiplication-by-spectators). Either gaugino can be moved from one arc to the other since multiplication by its difference kills this factor. The reversal part already contains $LM$, so any additional gaugino kills it.

Denote substitution in a word by a hat. For $[x,y]$ the commutator and the complementary cuts at $z$ are unchanged. For $[y,z]$ the complementary cuts are precisely at the original $x$ positions. In either case reversal of a substituted arc is the substitution of its skew reversal.

For $[z,x]$ there are extra cuts at $y$ inside each substitution at an old position $A x B$. With $0\le i<n$ the arcs are
$$
 \widehat A y^i,\qquad y^{n-1-i}G\widehat B .
$$
Expanding $[z,G y^n]$ by the derivation rule and cycling the factors gives $[z,y]$ with the opposite orientation. Its cuts at that old $x$ have arcs
$$
 y^{n-1-i}G\widehat A,\qquad \widehat B y^i .
$$
The split terms agree after replacing $i$ by $n-1-i$, cycling each trace and moving $G$ between them. For the reversal term only the scalar case occurs. Its two words with $LM$ appended are cyclic rotations of
$$
 y^i\widehat A^{\rm rev}y^{n-1-i}\widehat B .
$$
Here use the same $i$ on the two sides. The signs have exponents $|\widehat A|+i$ and $|\widehat A|+n-1-i$, equal modulo two since $n$ is odd. This cancels every extra cut. All other terms are the substituted original equation. The check works for each word and with arbitrary spectators, since the joins vanish in this quotient.

## Application to normalized pencil components

Use the orthogonal form of the auxiliary Pauli coordinates and the shifted vector $\widehat U$ of the [normalized construction](../orthogonal_descent_20261219/NINTH.md#twenty-six-independent-requirements-at-grade-six). For a null vector $u$ the substitution
$$
 \widehat U\longmapsto\widehat U+G u(u\cdot\widehat U)^{n-1}
$$
has the form just proved. Choose $y=u\cdot\widehat U$, a coordinate $x$ varying by one under translation along $u$, and a second unchanged coordinate. A constant gaugino translation also preserves the equations. One may first substitute in the columns and then translate them, including inside each longer path. For several insertions compose substitutions with independent markers. The [spectator property](../orthogonal_descent_20261219/RESOLVENT.md#the-equations-and-multiplication-by-spectators) allows multiplication by any fixed closed traces.

For a component of the normalized squared norm containing $n$ scalar slots and $g$ gauginos, the null substitution gives twice the null power of degree $n$ times that gaugino word. The trace part of a scalar polynomial of degree $n$ is the quadratic form times a polynomial of degree $n-2$. Use the latter polynomial and its gaugino word in a closed trace. The [scalar congruence](../orthogonal_descent_20261219/RELATIONS.md#the-path-filtration) gives the missing trace part with a nonzero multiplier. Null powers span the traceless component by divisibility of their annihilator by the quadratic form.

For a product, keep one marker for each occurrence, including distinct odd markers for distinct single-gaugino components. At the same defect the term using the maximum number of components is the product of the individual variations. Several variations in one component give fewer factors. The constant part of the scalar congruence uses a larger determinant and hence smaller defect. Induction in these two counts gives the full span. Polarize before projecting to the dotted singlet, so this also includes four single-gaugino components. This is a spanning argument on the dual normalized chart. No claim of independence of all paths is used.

## Common columns

Let $N$ be the defining dimension, $p$ the fixed charge parameter, $c=N-p-2$, and $j$ the scalar grade. For a fixed product of these substitutions and spectators let $e$ be the sum of $n+g/2-2$ over its components and $b'$ half the total number of gauginos on them. The open degree is $p+2j+3-e$, and the free mixed power is $m'=p-j-3-b'$. Use the native determinant divisor $D_{j,0}$ and the factor $m'!/2^{m'}$.

Apply the substitution to the [paired resolvent identity](../orthogonal_descent_20261219/RESOLVENT.md#native-determinant-extraction) before extracting the independent markers. The substitution preserves the equations with the same determinant multiplier. Every term includes the same six shifts. Spectators are independent of the spectral argument. With $\delta=2j-c-e$ the scalar part of the residue is
$$
 a^{m'} u^{\delta+m'}(1+2x)^\delta(1+x)^{m'},\qquad
 x=\hbar(\det X)a/u ,
$$
where $u$ now denotes the paired spectral coordinate, $a$ its even mixed series, and $X$ the scalar marker matrix in the original basis. After extracting $x^{j-s}$, the remaining powers of $a,u$ are $p-s-3-b'$ and $2p+s-1-N-e-b'$. Both are independent of $j$. The determinant pairing removes $D_{j,0}/D_{s,0}$. Since $e+b'$ is even, only even $s$ survive. Thus for every $j$ the **same whole columns**, including their internal corrections, have coefficients
$$
 [x^{j-s}](1+2x)^{2j-c-e}(1+x)^{p-j-3-b'} .
$$
The argument only requires an identity when $\delta\ge0$. The column at a lower even grade is defined even when the corresponding pencil would not vanish at finite colour.

For odd $j$, the first coefficient is $2\delta+m'$. When $\delta\ge2$, subtract $2\delta+m'$ times the same divided row in grade $j-1$, with its extra power of $\hbar$. This removes the entire column at $s=j-1$. With
$$
 P_i=[x^i](1+2x)^{\delta-2}(1+x)^{m'},
$$
the coefficient at $s=j-3$ is
$$
 P_3+4P_2+4P_1-(P_1+4)(P_2+P_1)
 =P_3-P_1P_2-P_1^2 .
$$
It is strictly negative if $P_1>0$. Indeed in $P_1P_2$ the products of three distinct factors already give $3P_3$.
