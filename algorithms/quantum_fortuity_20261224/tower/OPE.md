# Two-point coefficient of the first nonzero product

[Physical result](README.md) · [Mode argument](PROOF.md) · [Finite contractions](poles.py)

Use the [two odd fields and their flavour representation](PROOF.md#the-first-top-and-the-two-allowed-channels). The superscripts $\mathrm{high},\mathrm{low}$ below select the extreme **flavour** components. The argument $x$ selects a linear combination of the two **chiralities**. Define $K_1(x,y)$ by the vacuum term
$$
 \langle B^{\mathrm{high}}(x,z) B^{\mathrm{low}}(y,0)\rangle
   = K_1(x,y) z^{-n}.
$$
The flavour vectors use ordered positive directions and their respective symplectic partners. Keep the original two-point coefficient throughout. Only a ratio is evaluated.

## Bringing together two highest components

Use the symmetric meson currents on an isotropic half of flavour space, written as the matrix $M=Q^tQ$ on its $m$ positive columns. The opposite diagonal currents use the matching negative columns. Here $Q$ is the quark matrix of the [Higgs calculation](../SQCD.md#charges-and-the-operator). These current conventions are equivalent to the flavour action on the quark fields of [Beem et al., (3.31)](https://arxiv.org/abs/1312.5344). In the symplectic frame paired from positive to negative the two diagonal matrices are $2E_{i,m+i}$ and $-2E_{m+i,i}$ for flavour position $1\le i\le m$, with $E_{ij}$ matrix units. This fixes the factors of two for the given symmetric mesons.

Two highest components have total positive flavour charge $2m$. All poles and the constant term are in the vacuum current sector by the [first-top argument](PROOF.md#two-successive-lowerings-commute). At least $m$ currents are required. Hence the pole order is at most two. A double pole can contain only mode-minus-one currents on the positive half. The weight $(2^m)$ highest vector there is unique and is $\det M$ by the symmetric-matrix decomposition. The positive-half currents have regular products with each other and with every highest $B$.

Apply once each of the $m$ opposite diagonal current modes of number one to the double-pole coefficient. Acting on the original product they act only on the field at $z$, supplying $z^m(-2)^m$ and reversing the first flavour vector. Reversing the flavour arguments of the invariant pairing contributes $(-1)^m$. The result is $2^m K_1(x,y)$. On $\det M$ the same modes give $2^m n!/2$, as computed below. Thus
$$
 [z^{-2}]\,B^{\mathrm{high}}(x,z) B^{\mathrm{high}}(y,0)
   =\frac{2K_1(x,y)}{n!}\det M .
$$
The orientation factor $n!/2$ equals the number of [ordered assignments of the $m$ quarks](../PHOTON.md#the-extra-colours-and-the-two-chiralities) leaving an unordered pair of colours. This Ward computation holds with the chiral two-point pairing and makes no free-field identification of the full physical algebra.

## The fermion contraction

Write $v_p^{\mathrm{high}}(x)$ for the first coefficient obtained by dividing $p$ highest insertions on the vacuum by $\prod_{i<j}(z_i-z_j)$ and setting all positions to zero. By regularity it is the coefficient with exponents $p-1,p-2,\ldots,0$. The derivatives of these orders therefore occur with their Taylor factorials and in descending order. Use the same construction for the lowest flavour. Write $K_p(x,y)$ for the coefficient of $z^{-2h_p}$ in the two-point function of the highest and lowest vectors, with $h_p=p(n+p-1)/2$.

First bring together two **highest** vectors of degree $p$. Each elementary cross-pair can supply the double pole computed above. Its coefficient and any simple-pole coefficient commute with the highest fields in the following precise sense. Their products have no singular part. Indeed the simple pole is half the derivative of the double-pole coefficient. To see this, the part symmetric in $x,y$ vanishes through degree zero by the same-polarization zero. Exchanging two odd fields then interchanges $x,y$ and shifts the origin of the coefficient fields. Comparing the simple poles gives the factor $1/2$. Positive-half mesons and their derivatives all act regularly. Thus repeated commuting of modes produces ordinary signed pair contractions for the highest pole.

At derivative orders $i,j=0,\ldots,p-1$ the double-pole contribution, with the meson factor and the common coefficient removed, is
$$
 [z^{-i-j-2}]
 \frac{\partial_z^i\partial_w^j}{i!j!}(z-w)^{-2}\big|_{w=0}
 =(-1)^i\frac{(i+j+1)!}{i!j!}.
$$
The maximal pole has order $2p+2\binom p2=p(p+1)$. It uses all cross-pairs, and no derivative may land on a coefficient field. The sign of bringing the odd pairs together is $(-1)^{p(p-1)/2}$ times the sign of the matching. The row signs cancel the common sign. Reversing the order of both rows and columns has no effect. Finally
$$
 \det_{0\le i,j<p}\frac{(i+j+1)!}{i!j!}=p!.
$$
Indeed divide row $i$ by $i+1$. Column $j$ becomes the degree-$j$ polynomial $\binom{i+j+1}{j}$ in $i$ with leading coefficient $1/j!$. The Vandermonde on $0,\ldots,p-1$ cancels all those factorials. Therefore
$$
 [z^{-p(p+1)}]\,v_p^{\mathrm{high}}(x,z)v_p^{\mathrm{high}}(y,0)
   =p!\left(\frac{2K_1(x,y)}{n!}\right)^p (\det M)^p .
$$

## Pairing the determinant

Apply the mode of number one of each opposite diagonal current $p$ times. The extreme vector $v_p$ is annihilated by the positive currents by the [leading-degree Ward identity](PROOF.md#attaining-the-bound-and-splitting-the-modules), whether or not its value has been shown nonzero. The positive modes on the left therefore act at $z$ alone. Each direction must be reversed on all $p$ factors. The resulting coefficient after accounting for the factor $(-1)^{mp}$ from exchanging the finite flavour vectors is
$$
 2^{mp}(p!)^m K_p(x,y).
$$

On the current expression the same matrix element can be evaluated with $n$ free symplectic boson systems, since it is entirely in the affine vacuum module. Their level $-n/2$ fixes the same vacuum commutators. On polynomials of undifferentiated positive quarks, mode one of an opposite diagonal current is the column Laplacian. The two cross-contractions with a negative pair have the same sign. Equivalently the mode on a single diagonal meson gives $2n$, and on two different factors gives the nested current bracket. These are the two terms used by [the direct mode calculation](poles.py).

For the last quark column $u$, the Gram determinant is the preceding determinant times $u^t P u$, where $P$ projects orthogonally off the span of the earlier columns. With $i$ columns in this step its rank is $n-i+1$. Work first on the dense open set of nonzero preceding determinants so the projection is defined. For $j\ge1$ the column Laplacian $\Delta_u$ gives
$$
 \Delta_u (u^t P u)^j=2j(n-i+1+2j-2)(u^t P u)^{j-1}.
$$
After $p$ applications the last column is gone. Repeating for all columns gives the polynomial identity
$$
 \left(\prod_{i=1}^m\Delta_{Q_i}^{\,p}\right)
             \det(Q^tQ)^p
 =2^{mp}(p!)^m\prod_{j=0}^{p-1}\frac{(n+2j)!}{(2+2j)!},
$$
where $Q_i$ denotes the $i$th positive column. In particular the $p=1$ case gives the value used for the double pole. Cancelling the common factors yields
$$
 \boxed{\displaystyle K_p(x,y)
   =p!\left(\frac{2K_1(x,y)}{n!}\right)^p
     \prod_{j=0}^{p-1}\frac{(n+2j)!}{(2+2j)!}.}
$$
For $p=2$ the fermion determinant is $6-4=2$. The two-point ratio is $2(2/n!)^2(n!/2)((n+2)!/24)=(n+1)(n+2)/6$. It is independent of the scale of either elementary field. It is a chiral two-point coefficient, with no conversion into a four-dimensional anomalous dimension.
