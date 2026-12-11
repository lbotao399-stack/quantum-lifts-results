# Exact local colour contraction and the closed-path term

This note uses the defining orthogonal trace, the original `S`, the native
`T_C` completeness convention, and the already numbered relation rows
`R54,R55`. It proves a local insertion identity. It does not prove the full
first-image formula or a contribution of `-1/2` per unmarked mixed path.

## 1. The complete local contraction

The completeness tensor used by the native `_fierz` routine is

\[
\sum_C(T_C)_{ij}(T_C)_{kl}
=\delta_{il}\delta_{jk}-\delta_{ik}\delta_{jl}.
\]

The identity colour matrix is written as `1` below. The gauginos retain their
dotted spinor indices. Their colour matrices are skew, and their entries
are Grassmann odd, so

\[
\lambda_{\dot\alpha}^{\mathsf T}=-\lambda_{\dot\alpha},
\qquad
(\lambda_{\dot\alpha}\lambda_{\dot\beta})^{\mathsf T}
=-\lambda_{\dot\beta}\lambda_{\dot\alpha}.
\]

The completeness tensor therefore gives the three literal matrix identities

\[
\begin{aligned}
\sum_C T_C^2&=(N-1)\,1,\\
\sum_C T_C\lambda_{\dot\alpha}T_C&=\lambda_{\dot\alpha},\\
\sum_C T_C(\lambda_{\dot\alpha}\lambda_{\dot\beta})T_C
&=\operatorname{Tr}_N(\lambda_{\dot\alpha}\lambda_{\dot\beta})\,1
  +\lambda_{\dot\beta}\lambda_{\dot\alpha}.
\end{aligned}
\]

Expanding all four commutator terms, without omitting a colour loop, yields

\[
\begin{aligned}
\sum_C[T_C,\lambda_{\dot\alpha}][T_C,\lambda_{\dot\beta}]
&=\lambda_{\dot\alpha}\lambda_{\dot\beta}
 -\operatorname{Tr}_N(\lambda_{\dot\alpha}\lambda_{\dot\beta})\,1
 -\lambda_{\dot\beta}\lambda_{\dot\alpha}\\
&\quad -(N-1)\lambda_{\dot\alpha}\lambda_{\dot\beta}
 +\lambda_{\dot\alpha}\lambda_{\dot\beta}\\
&=(3-N)\lambda_{\dot\alpha}\lambda_{\dot\beta}
 -\lambda_{\dot\beta}\lambda_{\dot\alpha}
 -\operatorname{Tr}_N(\lambda_{\dot\alpha}\lambda_{\dot\beta})\,1.
\end{aligned}
\]

Restoring the original dotted orientation and
`S=Tr_N(lambda_plus lambda_minus)`, the antisymmetrized pair is

\[
\begin{aligned}
&\sum_C\bigl([T_C,\lambda_+][T_C,\lambda_-]
             -[T_C,\lambda_-][T_C,\lambda_+]\bigr)\\
&\qquad=(4-N)(\lambda_+\lambda_- -\lambda_-\lambda_+)-2S\,1.
\end{aligned}
\]

Its trace is exactly

\[
2(4-N)S-2NS=-4(N-2)S.
\]

The local result has both an open mixed path and a closed trace. Neither
term may be discarded in a later Pfaffian calculation.

## 2. The identity-colour insertion in the Pfaffian

In the native `Pf(J+A)/Pf(J)` expansion, marking one identity-colour path
in the auxiliary identity direction is differentiation in the `J`
direction. At homogeneous Pfaffian degree 21 this is `(N-20)` times the
degree-20 coefficient with that marked path removed. In the exterior-power
expansion the coefficient identity is

\[
21\binom{N}{21}=(N-20)\binom{N}{20}.
\]

The stable trace identity follows for unrestricted defining dimension and
then is a polynomial identity in `N`. No division by a binomial coefficient
at finite `N` is required.

The native single marked mixed-path row `R54` has Pfaffian degree 21 at the
SO(19) target. The closed row `R55` uses the canonical trace tuple returned
by `orthogonal_glueball_second_pair.S`. That tuple has the order
`(lambda_minus,lambda_plus)`, whose trace is `-S`. Thus `R55` is `-S` times
the degree-20 Pfaffian coefficient with the same determinant-fourth scalar
contraction, all six single-ghost markers, and two unmarked mixed paths.
This is also the reason for the explicit minus sign in the native
`commuting_coefficient` closed-row branch.

Consequently the isolated antisymmetrized commutator-pair insertion of
Section 1, contracted through this Pfaffian coefficient, is

\[
(4-N)R_{54}+2(N-20)R_{55}.
\]

At `N=19` this is

\[
-15R_{54}-2R_{55}.
\]

The independently verified full ordered relation table gives

\[
R_{54}=-\frac54R_1+\frac12R_9+\frac32R_{18},
\qquad
R_{55}=-\frac78R_1+\frac12R_9+\frac34R_{18}.
\]

The same local insertion is therefore exactly

\[
-15R_{54}-2R_{55}
=\frac{41}{2}R_1-\frac{17}{2}R_9-24R_{18}.
\]

These are complete ordered identities, because the relation table was
verified on the entire injective 211-coordinate flavour frame and every
one of its 59169 ordered coordinates is reconstructible.

## 3. The remaining uniform calculation

The proposed full first-image multiplier can be rewritten as

\[
\begin{aligned}
\frac{2N-3p-3r-1}{2}
&=N+1-\frac{(p+2r+3)+(2p+r)}{2}\\
&=N-(p+2r+3)+1-\frac{p-r-3}{2}.
\end{aligned}
\]

The first parenthesis is the source's native Pfaffian degree, and
`p-r-3` is its number of unmarked mixed paths. The proposed expression is
therefore the Pfaffian partial-trace factor minus one half for each
ordinary mixed path. When `p=r+3`, there are no ordinary mixed paths.

This rewrite does not prove that the native `Q1 h` contraction equals that
factor. The raw reversal primitive includes its explicit factor `1/2`;
the tensor-natural primitive also includes all dihedral presentations with
their factor `1/(2*length)` and the odd-factor multiplicity. The local closed
term above must be combined with every internal split, every join to an
even spectator, and every repeated trace-factor multiplicity before a
coefficient `-1/2` can be assigned to an ordinary edge. That complete
cut/join identity remains unproved. The fixed SO(19) source calculation
tests it independently without assuming the proposed proportionality.
