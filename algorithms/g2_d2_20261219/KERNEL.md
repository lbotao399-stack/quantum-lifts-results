# From the native jets to the two projected operations

Use the divided letters and invariant pairing of the [relative complex](../n4_d2_20261219/WARD.md). In particular $Q_0\Psi=\frac12[\Psi,\Psi]$. The positive orders use the [ordered fan](../pure_jet_orders_20261205/FANS.md) with reversal weight $1/2$ on labelled paths. The two signed weights **before** this reversal factor are
$$
2\int_{0\le r\le s\le1}dr\,ds=1,\qquad
-4\int_0^1 t_1\,dt_1\int_0^1t_2\,dt_2
\int_0^1 t_4(1-t_4)\,dt_4=-\frac16 .
$$
The sign from the three flavour differences and the odd fields must still be included. Colour uses the interaction path with the bracket of $\mathfrak g_2$ at every vertex. No completeness identity for defining matrices of a classical group enters here.

## Signs and ordinary polarization

Transpose the Taylor diagrams. An ordered list of $k$ Taylor slots now gives one exterior block of size $k$. The three flavour basis vectors are even and the two dotted basis vectors odd in this exterior algebra. For computations on ordinary even vectors introduce anticommuting auxiliary coefficients on the odd basis vectors. More explicitly, take odd variables $\xi_i$, put the linear combinations of these variables for the three original odd arguments, and put $\sum_{\substack{i\\\mathrm{test\ slots}}}\xi_i c_i$ for each commuting argument, with its own odd coefficients $c_i$. Extract the multilinear coefficients with the $\xi_i$ on the left. This realizes the exterior-block convention directly on the generating series. Recover actual components by collecting the $c_i$ in slot order. The two total dotted degrees together are even at every stage used here.

Thus the ordinary block has parity $k-1$ modulo two. Interchanging equal-length blocks gives sign $(-1)^{k-1}$. Repeated dots inside a block commute in the original Taylor variable and give the original factorial on differentiation. For an ordered split of a block of size $i+j$ the first $i$ slots and the last $j$ slots acquire the sign $(-1)^{i(1+j)}$. Indeed, commuting the first field through the other $j$ odd variables and extracting the coefficient of the odd differential gives exponent $(i+1)j+i+j$. Multiplication by $\binom{i+j}{i}$ sums the shuffles, with a further factor $1/2$ for $i=j$. This is the classical split used in the computation.

Write $C$ for evaluation of a triple on the three flavours in native order $0,1,2$, so $C(0,1,2)=1$ with alternating extension. Write $Z$ for the inserted dotted pair $+\otimes- - -\otimes+$. It is a **horizontal** strip after transposition because the two dotted basis vectors are odd. A vertical strip is an exterior power. Splitting the tensor slots of a block means taking the alternating average of all its ordered slots. Merging into an exterior block is the quotient map. In particular the coefficient of the alternating inclusion into the tensor power is $1/k!$ times the signed sum over permutations. This convention follows by composing quotient and inclusion.

## Colour factors

Let $B$ be the path-basis inclusion of the adjoint in the tensor square, built from the unique highest line in `colour.py`. Let $\mu B$ be the actual transpose of the bracket for the supplied invariant pairing. Define $P$ here to be the inverse of $B$ on this summand, zero on the other summands. If the native quadratic Casimir of the adjoint is $24\lambda$, its eigenvalue on short-root-first Dynkin labels $(x,y)$ is
$$
\lambda(2x^2+6xy+6y^2+10x+18y).
$$
This follows by evaluating $(\Lambda,\Lambda+2\rho)$ using the Cartan matrix with rows $(2,-1),(-3,2)$. Retaining both $\lambda$ and $\mu$ accounts for the supplied metric and for the colour basis. Both are nonzero. Write $K$ for the two-adjoint Casimir difference in units of $\lambda$. In an arbitrary preceding colour channel it equals the total three-factor Casimir minus the two preceding pair interactions and the single-factor terms. The second preceding interaction is the conjugate of the first by the last transposition. This gives `interaction`.

For a basis $t_i$ and its metric-dual basis $t^i$,
$$
[t_i,X]\otimes[t^i,Y]=\frac{\lambda}{2}K(X\otimes Y),
\qquad
[\, ,\,]\mu B=-24\lambda\,\mathrm{id}.
$$
The second sign follows by moving one adjoint action across the invariant pairing. Thus $[\, ,\,]=-24\lambda P/\mu$. For three input colours $X,Y,L$ and output tests $U,V$, the path tensor is $\kappa([[[U,X],Y],L],V)$. Contracting $[t_i,X]\otimes[[t^i,Y],L]$ with the tests gives its negative. The path is consequently $12\lambda^2/\mu$ times the operation which applies $K$ to the first two inputs and then $P$ to the last two. That operation is `fan` in `two.py`. These identities are invariant under changing the highest-line basis.

## One interaction on the reduced witness

The reduced source and first correction use only singles and pairs. An active pair of letters must supply three flavour slots. There are just two cases.

1. With block lengths $1,2$, project together to the vertical triple and replace it by the horizontal pair. Apply $K$ to the two colours.
2. With lengths $2,2$, put the surplus slot first, evaluate $C$ on the next three slots and insert $Z$. Interchange the surplus with the first new slot. Put the first output slot in a single and the remaining two in an exterior pair. The two colour tensors are $K$ and its output transposition.

In the common factor $\lambda/2$ the coefficients are respectively
$$
1,\qquad -\frac43,\qquad -\frac83 .
$$
Here is a component derivation. On the ordered input $(0),(12)$ the native exterior sign is $-1$. The auxiliary coefficients of two output dotted singles cross one odd field, giving another $-1$. For $(01),(2\ \mathrm{dot})$ the native sign on the flavour slots is $-1$. The relative first moments of the dotted argument at the two endpoints are
$$
2\int_0^1 ds\int_0^s r\,dr=\frac13,\qquad
2\int_0^1 ds\int_0^s s\,dr=\frac23 .
$$
Placing the surplus on the second output gives $-2/3$ on the original colour order. Reordering the case with surplus on the first output to single first gives $-1/3$ on the exchanged order in ordinary polarization. The exterior input pair of blocks contributes $1/2$ from selecting the second block first and $1/2$ from selecting its surplus slot. The two minus signs from the block exchange and extracting the second slot cancel. After putting the surviving slot on the second output, the unexchanged path starts with the **second** input. Hence the coefficients on $K$ and on its output transposition are $4(-1/3)$ and $4(-2/3)$. Equivalently the ordered angular rule on this test is $1/4$ times the exchanged colour assignment. For a surplus flavour, $(01),(02)$ gives native coefficients $+1,-1$ with the surplus on the left and right. After reordering both to a single and a pair, they give the same sum as the rule, since the surplus can come from either input and $(-4/3-8/3)/4=-1$. The odd differences identify this surplus at the two vertices. Flavour permutation and multilinearity exhaust the possibilities.

The first operation is summed over all choices of a single and a pair. The second is summed over unordered pairs of pairs. Shared strips are carried through all spectators. This gives the arrays `A`, `B` and `C` in the three columns of the one-interaction computation, before the displayed linear combination.

## Two interactions

Exactly three pair letters can supply the six slots. Take $(12),(02),(01)$. The sign of the odd coefficient in the identity path is $-1$. The exterior permutation of the three odd inputs cancels the sign change on permuting paths. Including the integral and reversal, each labelled path has coefficient $1/12$ on its colour tensor. Two successive vertical triples act on the three pairs with coefficient $1/2$ in the identity order. Indeed, the first pair supplies $1,2$ and only the $0$ of the middle pair can complete the first triple. The second triple is then $(2,0,1)$. Interchanging input pairs alternates this contraction. The exterior average over the three blocks consequently gives $1/12$ for each path. The output interleaves the two copies of $Z$ to put the first slots together and the second slots together. This crosses two odd dotted labels once. The signs internal to converting each dotted pair to an actual Taylor coefficient cancel between the two pairs. The resulting coefficient of the operation in `two.py` is therefore $-12\lambda^2/\mu$ before the Taylor recoupling. For a divided output the three raw dotted weights are $4,-2,4$, from $\binom2k(-1)^k((2-k)!k!)^2$ at $k=0,1,2$.

## Relative coefficient in the multiplicity spaces

Write the transposed shapes in row order. The direct path first removes both triples from $(6,6,6)$, arriving at $(4,4,4)$, then adds both horizontal pairs, arriving at $(4,4,4,2,2)$. The iterated first-order path passes through $(5,5,5,2)$. Moving a vertical triple past the first dotted pair changes the strip order at $(4,4,4)$. Only the latter intermediate shape contributes, by the strip test in [the proof](README.md). The content of a box is its column minus its row. The triple has contents $4,3,2$, and the pair has contents $-3,-2$. The coefficient of moving them past one another in the dual seminormal action is
$$
\prod_{\substack{u\in\{4,3,2\}\\\mathrm{triple\ contents}}}
\prod_{\substack{v\in\{-3,-2\}\\\mathrm{pair\ contents}}}
\left(1-\frac1{v-u}\right)
=\frac86\frac75\frac64=\frac{14}{5}.
$$
Every crossing must use its off-diagonal term to reach the exchanged strip assignment. The internal strip averages give one. To fix the direction of this factor, insert the first pair while the second triple is still present and then commute the latter to the right for evaluation. Resolving the identity before this commutation expresses the direct Taylor coefficient as $14/5$ times the product of the two one-step Taylor coefficients.

Specifically, let $\alpha,\beta$ be the two matrix elements on the Taylor highest lines of contracting the last chosen vertical triple by $C$ and appending $Z$, in that order. The relevant even subgroup types are the flavour determinants of powers $6,5,4$ and the dotted determinants of powers $0,1,2$. Each highest line has multiplicity one. The direct coefficient is nonzero. Contracting a column of the three-flavour rectangle twice gives its determinant of power four, and adjoining the two dotted pairs has nonzero projection on the two new rows. This last statement follows also by taking the Young tensor with the first three rows filled by the respective flavours and the last two rows filled with the two dotted labels in order. Row symmetrization alternates the dotted labels, and the column antisymmetrizer has a nonzero coefficient on this tensor. Thus $\alpha\beta\ne0$.

The classical matrix used below is the actual $Q_0$ divided by its colour-coordinate factor $\mu$. If $v$ is the solution of the first matrix equation in these coordinates, the native first correction in the indicated summand is $\alpha\lambda v/(2\mu)$. The native second residual has common factor $\alpha\beta\lambda^2/(4\mu)$. Its remaining coefficient on the direct matrix relative to the indirect matrix is
$$
\frac{-12\lambda^2(14/5)/\mu}{\lambda^2/(4\mu)}
=-\frac{672}{5}\equiv-34\pmod{251}.
$$
The factor follows before any residual is computed. The classical closure test on the two arrays uses this value independently.

These matrix elements only factor the Taylor coordinates. For a general lifted vector use the entire native kernel, including higher letters. All additional coefficients have denominators prime to 251 in the reduced matrices. In fact the colour tensors factor in the same way, all ordinary strip averages and changes of Young coordinates use hook lengths or content differences of modulus below 251, and the integrals use factorials of orders below 251. For a general active triple the two exterior triples still project through $(5,5,5)$ then $(4,4,4)$, and the two dotted pairs still use $(4,4,4,2)$ before the final shape. Thus the same highest-line coefficients factor out. Terms on components vanishing modulo 251 reduce to zero.
