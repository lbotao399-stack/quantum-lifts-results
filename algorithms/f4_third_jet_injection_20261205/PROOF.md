# The complete third-jet summand maps injectively

For the four original first jets $X_i$, with $i=0,1,2,3$, the classical differential of each third jet is

$$
Q_0 Z_{ijk}=[X_i,Y_{jk}]-[X_j,Y_{ik}]+[X_k,Y_{ij}],\qquad i<j<k.
$$

Let $J(X)$ be the matrix of this substitution, with one row per triple and native colour and one column per pair and native colour. It has $4\cdot52=208$ rows and $6\cdot52=312$ columns. At the [registered integral quadruple](REGISTRATION.md), expansion of the commutators in the original 26-dimensional representation gives

$$
\det J(X)_{[:,\,\text{selected columns}]}=11\pmod{1009}.
$$

The [second calculation](verify.py) uses the 52-dimensional adjoint structure constants to reproduce all $208\cdot312=64896$ integer entries. It computes the integer determinant of the same submatrix. The six substituted brackets obey all 208 Jacobi equations. [Native matrix and columns](native.json.gz) · [Integer determinant](verification.json)

Write a cochain linear in $Z$ as a row of 208 polynomial coefficients in the entries of the four first jets. Applying $Q_0$ multiplies this row by $J(X)$. The selected minor is a nonzero polynomial because its value at the registered quadruple is nonzero. Multiplication by the adjugate of that minor sends any kernel row to the same row times its determinant. The coefficient ring is a polynomial ring over the rationals, hence a domain. Every coefficient in the kernel row vanishes.

The ordinary-flavour character at $(4,4,4,2)$ gives 904 invariant cochains with eleven first jets and one third jet, so their image has dimension **904** and their kernel has dimension **0**. The two-second-jet source has dimension 9103. Its image and its intersection with these 904 directions still enter the incoming rank.

Run `python -B jacobi.py` and `python -B verify.py` in this directory with NumPy and python-flint.
