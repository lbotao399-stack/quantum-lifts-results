# Orientation relative to the two physical preparations

Use the [registration](REGISTRATION.md) with its [pre-measurement correction](CONTROL.md). The statistic is an off-diagonal three-point amplitude, equivalently a first spectral moment **in the prepared states**. It tests randomness of eigenvectors relative to superconformal descendants. The two original insertions give the same statistic in this spin sector. A third physical insertion gives a further independent direction at two and three dots. No gaps are combined. The hypotheses leave spacings, accidental degeneracies and all relations among the probes arbitrary except for the prescribed bounds and the explicit ordered control.

## Symmetry and statistic

At zero vacuum angle take the real compact form on colour tensors. The bracket, contraction, ordering signs, compact raising equations and Wick weights of the [block calculation](BLOCKS.md) are real in a real skew basis with constant letter phases stripped. The phases are a unitary change of coordinates by the physical Taylor dictionary. The joint harmonic kernel therefore has a real orthonormal frame, as do the two external spaces. Each marked form is real symmetric there. Conjugation squares to one on multiplicities. Any skew invariant structure on a compact spin factor acts on the already extracted replicas. The 3, 3 and 1 flavour dimensions at $k=1,2,3$ and the $k+1$ magnetic copies are counted once. Reflection, fermion parity, total Cartan charges and the highest left component are fixed. Length is resolved by the contractions. The test at $s=0$ uses every multiplicity there. Other lengths have exactly zero cross terms and weight zero in these preparations.

For one probe let $A$ denote its matrix after subtracting the lower endpoint times the metric and dividing by the window width in orthonormal coordinates. Thus $0\le A\le1$. Write $u$ for a real unit vector in the rectangular preparation and $v$ for one in the translated preparation. They are orthogonal. For complex coordinates the real part below is understood. With the complete three-point tensor,
$$
 2\operatorname{Re}\left\langle\frac{v+u}{\sqrt2},
 A\frac{v-u}{\sqrt2}\right\rangle
 =\langle v,Av\rangle-\langle u,Au\rangle .
$$
The two cross terms cancel by Hermiticity, even when both are nonzero. In any physical diagonalization each quadratic value is the sum of eigenvalues with their full squared overlaps. Summing a degenerate eigenspace gives its total weight. The contrast is the mean over the two full preparations. All changes of external coordinates act on the prepared columns and the Gram and insertion forms simultaneously, so the number is invariant. [review.py](review.py) checks an exact shear with nonzero cross terms.

The null takes a **single** orthogonal conjugation of all the complete $m$-dimensional tensors relative to these preparations. This preserves their entire joint commutant by conjugation, even if it is large. Every relation among the forms in [the Wick calculation](RESPONSE.md) is retained. The compact replicas transform identically. This is a test of their orientation, including that of any common eigenspaces, relative to the specified external states. In particular it can reject precisely because supersymmetry fixes overlaps. It would be invalid to interpret rejection as evidence about spacings within some common eigenspace, or as a test of a model already conditioned on those overlaps. It makes no independence assumption for the two preparations, the three probes or different blocks.

## Simultaneous control

For a uniformly rotated real unit vector $u$ and two distinct real coordinates $i,j$, permutation and sign symmetry and the rotation through $\pi/4$ give
$$
 \mathbb E[(u^i)^4]=3\mathbb E[(u^i)^2(u^j)^2]=\frac{3}{m(m+2)} .
$$
The second equality follows by squaring its norm. Diagonalize $A$. The mean is $\operatorname{Tr}(A)/m$ and
$$
 \operatorname{Var}\langle u,Au\rangle=
 \frac{2}{m+2}\left(\frac{\operatorname{Tr}(A^2)}m-
 \frac{\operatorname{Tr}(A)^2}{m^2}\right)
 \le \frac1{2(m+2)} .
$$
The inequality uses $A^2\le A$. Each ensemble average has at most this variance by convexity. Their difference has mean zero and variance at most $2/(m+2)$ by the square inequality. The probability of exceeding $1/5$ is at most $50/(m+2)$. Even before selection the simultaneous false-positive bound on the 54 tests is
$$
 \frac{54\cdot50}{300002}=\frac{1350}{150001}<\frac1{100}.
$$
The actual sum in [data.json](data.json) is less than $1/2500$.

Independently, let $t$ be the translated dimension. The matrix of the difference of uniform ensembles is traceless with squared norm $1/h+1/t$ in the trace inner product. Conjugating it by a Haar orthogonal matrix makes its covariance scalar on traceless symmetric matrices. Indeed an invariant subspace containing one nonzero diagonalized traceless matrix contains a diagonal difference by subtraction of a transposition. Permutations and plane rotations then span the whole space. Therefore the exact contrast variance is
$$
 \frac{(1/h+1/t)\operatorname{Tr}[(A-\operatorname{Tr}(A)1/m)^2]}
 {m(m+1)/2-1} .
$$
Bounding the trace by $m/4$ and applying the square inequality at the same threshold gives a simultaneous probability less than $1/10^7$ in [the independent calculation](review.py).

In the [ordered reference](CONTROL.md) each mean moves by at most $1/128$ under the full allowed perturbation. The smallest guaranteed contrast is $9/32-1/32-2/128=15/64>1/5$, so simultaneous power is one. For a concrete mixed example take diagonal entries $3/128,31/64,3/16$ on the two preparations and their complement respectively. Couple one coordinate from each by putting $1/512$ in every off-diagonal position of that triple. The perturbation norm is $1/256$. Use this same matrix on both original probes and three fifths of it on the third. Its eigenvalues are in $[0,1/2]$ by the row bounds. It obeys all the mark inequalities with zero double-dot form. This works at every selected size. The third control can also have a nonzero double-dot contribution for $k>1$: increase its diagonal by $1/1024$ on a single spectator coordinate outside this triple. In window units the third form is three fifths of the first plus two fifths of the double-dot form. The latter increase corresponds to double-dot weight $5/2048$ there, strictly inside the permitted one-field triangle at first weight $3/16$.

## Growing sizes

At each odd $p\ge13$ the stable preparations exist and the tested multiplicity tends to infinity. To see this in the stable trace algebra, use the determinant of the flavour Gram of quadratic traces. This is a nonzero scalar-weight polynomial with rows $(2,2,2)$. A second polynomial with rows $(4,4,4)$ uses three fully symmetric quartic traces, contracting corresponding slots of the three with a flavour volume four times. On a diagonal quartic with all three pure coefficients one this gives six. These two scalar polynomials involve disjoint stable connected generators, hence are algebraically independent. They are killed by the Taylor lowerings since they are terminal. In the free stable trace algebra multiplication by a nonzero polynomial in the even generators is injective, also on the exterior factors.

Take one nonzero stable lowest rectangle at $p=13$ and a terminal parent of each required dotted and flavour type there. Multiply each by every monomial of the two polynomials with first-row increment $p-13$. Their number is $\lfloor(p-13)/4\rfloor+1$. The images are independent for each initial vector by the same polynomial argument. They stay in the required compact types by the determinant shifts. The rectangular images still obey the lowering equations by Leibniz. The finite specialization is injective on all these stable classes, by the faithful source and preceding lengths. The substitutions and translations in [the preparation proof](BLOCKS.md#rectangular-and-translated-preparations) therefore give two orthogonal spaces of growing size. This argument uses the polynomial algebra only before specializing separately at the new rank.

For $1\le k\le3$ the rectangular mean dot count is at most $2/p$ and the double-dot probability at most $2/(p(p+1))$. The translated mean is at least one. Thus the first two contrasts are at least $(1-2/p)/2$ and the third at least
$$
 \frac3{10}\left(1-\frac2p\right)-\frac4{5p(p+1)}>\frac15
 \qquad (p\ge13).
$$
Their exact limits for each fixed $k$ are $1/2,1/2,3/10$. In contrast the conditional Haar variance tends to zero. The weighted drop at the transition is positive and bounded by $1/(m-1)$ in every probe. It tends to zero. The deterministic response persists on both sides even as the weight of the one disappearing state tends to zero.

The order of limits matters. Take physical cohomology at positive coupling first and then the fixed-rank weak limit of every correlator and preparation. At each fixed size, convergence in any full frame gives operator-norm convergence after using the positive metric. A change of at most $\epsilon$ in each normalized form in a transported frame changes the contrast by at most $2\epsilon$. The margins above and every finite weighted drop are strictly positive. The [cluster and Ward argument](BLOCKS.md#ward-test-for-actual-survivors) excludes even a much smaller splitting that could remove a prepared state. This justifies the limiting contrast at each fixed size. The subsequent large-size theorem concerns that sequence of limits. There is no bound uniform in rank on the size of a positive coupling interval. No inference is made about spectral rigidity, black-hole states or evolution at finite coupling.
