# Separate ordered actions at the four-colour singlet

[Full calculation](README.md) · [Action replay](chain.py) · [Component controls](ward.py) · [Receipt](control.txt)

Use the [relative ordered action](../../n4_d2_20261219/WARD.md) with $Q_0$ the classical split, $Q_1$ the ordered triangle and $Q_2$ the direct three-input action. At the thirteen-letter singlet of $SU(4)$ in positive charge conjugation, the [classical representative](chain.py) gives the following nonzero counts in the signed frames over the field with 251 elements.

| Projected column | Rows | Nonzero entries |
|---|---:|---:|
| $Q_1O_0$ in EEEB | 585,337 | 343,600 |
| $Q_0 Q_1O_0$ in EEEB | 319,555 | 0 |
| $Q_2O_0$ in DDDBB | 622,050 | 13,931 |
| $Q_0 Q_2O_0$ in DDDBB | 315,451 | 101,809 |
| $Q_1^2O_0$ in DDDBB | 315,451 | 101,809 |
| $(Q_0 Q_2+Q_1^2)O_0$ in DDDBB | 315,451 | 0 |

The last cancellation is coordinatewise. This proves the direct term cannot be dropped for this representative whenever the first equation is solved. For every solution $Q_0O_1=-Q_1O_0$ the first Ward identity gives
$$
Q_0 Q_1O_1=-Q_1 Q_0O_1=Q_1^2 O_0 .
$$
Thus neither summand of the second obstruction is closed separately. This cancellation alone leaves the cohomology class of the sum undetermined.

## A full correction in the EEEB projection

Adjoin $Q_1 O_0$ to the $700\,509$ columns of the split from length twelve, omitting the preceding $344\,503$ pivot coordinates. The augmented system gives
$$
700\,509+1-344\,503-355\,786=221
$$
independent solutions. The first solution has coefficient 62 on the extra column. Since $62\cdot166=41\cdot251+1$, multiplying that solution by 166 gives a particular correction modulo 251. Its support has $352\,101$ coordinates. The [calculation](project.cpp) re-evaluates the signed split on this vector and adds the stored first column. Every one of the $585\,337$ entries vanishes.

| DDDBB component | Rows | Nonzero entries at 251 |
|---|---:|---:|
| $Q_2 O_0$ | 622,050 | 13,931 |
| $Q_1 O_1$ | 622,050 | 618,821 |
| $Q_2 O_0+Q_1 O_1$ | 622,050 | 618,805 |
| $Q_0(Q_2 O_0+Q_1 O_1)$ | 315,451 | 0 |

The [replay](chain.py) checks the sum again from three separately saved columns. The counts describe a chosen representative. The [induced map](README.md) requires the complete quotient.

## Coefficients

Keep the [colour and Taylor factors](../../g2_d2_20261219/KERNEL.md#relative-coefficient-in-the-multiplicity-spaces) of the two successive triangles. Here $\mu$ is the nonzero scale of the bracket transpose in the chosen inclusion, $\lambda$ is the Casimir unit, and $\alpha,\beta$ are the successive Taylor determinant contraction and insertion elements. The first and second projected coordinates have common factors $\alpha\lambda/2$ and $\alpha\beta\lambda^2/(4\mu)$, respectively. Here the adjoint Casimir is $16\lambda$ by the [four-colour calculation](../transfer/casimir.py).

The first [two-edge interaction](../transfer/batched.hpp) is obtained by subtracting the two incident Casimirs from that of the combined pair. With spectators present, the Casimir on their sum with the two active edges also contains the two spectator interactions. Subtract the interaction with the first active edge and its conjugate under exchange with the second. The [full triangle](flow.hpp) evaluates both orders. In the [triangle integral](../angular/README.md#the-triangle-on-the-first-correction) expand the two complementary powers on the ordered region into the three interval lengths. Integrating the resulting monomials gives the factorial expression in `triangle`. This keeps derivatives on both outgoing letters.

For the [direct operation](direct.hpp) first exchange the three active inputs into each of the six path orders. Act on the first pair by the Casimir difference and collapse the last pair by the bracket projection. In a space with repeated colour paths the projection is computed by expressing the antisymmetric interaction in the bracket-transpose image. The code checks the matrix equation and the left inverse on every such space used.

The direct path moves the second removed vertical triple across the first horizontal dotted pair. The three removable contents are $4,3,2$ and the two inserted contents are $-3,-2$. Their [six exchanges](../../g2_d2_20261219/KERNEL.md#relative-coefficient-in-the-multiplicity-spaces) give
$$
\frac86\,\frac75\,\frac64=\frac{14}{5}.
$$
The factor on each ordered path, before its [angular weight](../angular/README.md), is
$$
\frac{16\lambda^2/(2\mu)}{\lambda^2/(4\mu)}\frac{14}{5}
=\frac{448}{5}.
$$
In the source residue there are only singles and five pairs. The three active letters must all be pairs. In the equal-block projection the graded permutation and the sign from interchanging the triple assignments cancel, leaving six weights $-1/6$. In particular the coefficient of the reduced three-pair operation is $-448/5$. The implementation applies the path signs before collecting the six terms. It also includes the other letter types for the rational lift.

## Smaller tests

In both colours [check.cpp](check.cpp) compares two implementations of the first triangle on every basis column at DDD in both signs. It checks the first Ward identity at DDD and CCCB, and all three terms of the second identity at DDD. With the two dotted counts first, the incoming compact top corresponds to $(0,0;4,4,4)$. For each source column the second identity tests
$$
Q_0Q_2+Q_2Q_0+Q_1^2=0
$$
including the output on noncycles.

| Colours | DDD columns | Second entries | Columns with all three terms nonzero |
|---:|---:|---:|---:|
| 3 | 1,072 | 25,173 | 471 |
| 4 | 3,920 | 188,883 | 1,193 |

The [record](control.txt) includes deterministic mixed columns at EDD and FDD. Those are sample checks. The [native angular calculation](../angular/README.md) checks the formula on the ordered component basis.
