# A doublet that is invisible in the leading product quotient

[Three endpoints](README.md) · [First pairs](ANOMALY.md) · [Explicit representatives](later.py) · [Full quotient](CHECKS.md)

In the four-colour sum-of-cubes theory take $(E,J_L,J_R)=(7,1/2,1/2)$ and negative charge conjugation. Of the eleven primitive fortuitous doublets **ten** are detected on the row with one plus dot and no minus dots. The last one comes from three copies of a scalar–gaugino bilinear. Its first term agrees in cohomology with a proper product. The prescribed completion survives outside the span of all products.

## Two ways to get a doublet

For the [word and ghost conventions](ANOMALY.md#the-two-boundaries) the following $V^X_+$ is minus twice the first [level-11 column](../FERMAT.md#why-the-rank-four-product-vanishes) after projection to negative charge conjugation. Keep the negative projection on the leading polynomial
$$
 4\,\operatorname{Tr}(XA)\operatorname{Tr}(XL_+)
 +3\,t_X\operatorname{Tr}(A L_+)-12\,\operatorname{Tr}(X^2 A L_+).
$$
The first correction in order `XL-L++`, `XL+L+-`, `XL+-L+`, `XL++L-` is $(4,-2,-2,4)$. A hat again includes the factor $\hbar c_1/c_0$ on that correction. The exact equation is
$$
 \mathbf Q\widehat V^X_\pm=16\hbar c_1 S G^X_\pm .
$$
Therefore for any scalar bilinear $J$ and flavour $X$ the doublet
$$
 \widehat L_J\star G_+^X-2J\star\widehat V^X_+
$$
is closed. Its leading class represents $32c_1\langle J,S,G_+^X\rangle_{d_1}$. The nine with mixed $J$ are independent after removing extensions and proper products. The nine with squared $J$ vanish in this quotient.

For the second construction take a scalar combination $\Phi$ and three endpoints $G_-^\Phi,G_+^\Phi,G_+^\Phi$. The last two factors multiply to zero by odd parity and the slot count. The first product has preimage $-\widehat H_{\Phi\Phi}/(96\hbar c_1)$ by bilinearity of the [two relations](ANOMALY.md#the-two-boundaries). Polarizing gives the cyclic sum for three flavours $X,Y,Z$ with repetitions allowed,
$$
 \widehat H_{XY}\star G_+^Z+\widehat H_{YZ}\star G_+^X+
 \widehat H_{ZX}\star G_+^Y .
$$
The first variation cancels in pairs by anticommutation of the $G_+$ factors. One may choose the same primitive for $XY$ and $YX$ for polarization. Using different ordered primitives changes the result by a proper product.

* For $XXY$ with $X\ne Y$, the answer is four times the first construction with $J=t_{XY}$ and $G_+^X$ in the primitive quotient.
* For $XYZ$ all distinct the result is independent of the preceding nine.
* For $XXX$ all three flavours give the same further direction. It first appears after a product has been removed.

## The exact subtraction

Use $V_X,V_Y$ for the **original** columns of the [level-11 calculation](../FERMAT.md#why-the-rank-four-product-vanishes), with active flavour $X$. Thus the combination $2\widehat V_X+\widehat V_Y$ is closed. Denote its negative charge-conjugation and spin-half projection by $\widehat U_{X;Y}$. Choose the same third field $Y$ in $H_{XX}$.

In the negative neutral sector, meaning all three scalar phase exponents zero modulo three, the following equality holds **in full finite cohomology** for $X\ne Y$,
$$
 [\widehat H_{XX}\star G_+^X-t_X\star\widehat U_{X;Y}]
 =\hbar\frac{c_1}{c_0}\,[120\,\widehat Z_X+72\,\widehat Z_Y].
$$
The word tables for $\widehat Z_X$ are below. Select negative charge conjugation and right spin one-half. The projectors at magnetic weight one-half use $1-J_-J_+/3$ on the first row and an additional factor $1-J_-J_+/8$ on the second. Here $J_\pm$ raise and lower the right spin.

| Row | Words | Coefficients in order |
|---|---|---|
| Leading | `XL+ AL-L+`, `XAL+ L-L+`, `XL-L+ AL+` | $2,-2,-2$ |
| Leading | `XX XL-L++`, `XXXL-L++`, `XXX-L+L+`, `XXX+L-L+` | $1,-4,2,4$ |
| First correction | `L-L-L+L++`, `L-L+L-L++` | $12,-12$ |

[The boundary check](later.py) reduces the difference against all incoming columns and identities. The explicit contact representatives in this check have the same connecting classes as the marked products, by the [calculation of the variation](CHECKS.md#contact-terms). The extension image in this sign and phase is **zero**, so their cohomology classes agree. This last step matters for a statement before dividing by products.

The three $\widehat Z$ classes are independent before quotienting by products. All pairwise differences lie in the product span. Modulo products their common image is nonzero, giving
$$
 [\widehat H_{XX}\star G_+^X]_{\rm primitive}
 =192\,\hbar\frac{c_1}{c_0}[\widehat Z_X]_{\rm primitive}.
$$
At zero coupling the left side has a product replacement. At nonzero formal coupling its image has rank one. An arbitrary closed completion of the same leading class can give a different answer. The secondary operation fixes the class modulo products by its two boundary equations.

## The two later singlets per flavour at level 14

There is a different use of the original three $V_X,V_Y,V_Z$. In each leading word replace the unique $L_+$ by
$$
 \left(L_- L_+-\tfrac14 S\,1\right)\epsilon
$$
with $\epsilon$ an auxiliary odd parameter. Move it to the right and take its coefficient there. Project to positive charge conjugation and right spin zero. The subtraction of the trace and the sign from moving $\epsilon$ both matter. Write $B_X,B_Y,B_Z$ for the results with active field $X$. In the order `XL-L-L++`, `XL-L+L+-`, `XL-L+-L+`, `XL+L-L+-`, `XL+L--L+`, `XL+L+L--` take the same two projections on the following first corrections.

| Column | Coefficients |
|---|---|
| $B_X$ | $4,7,9,-2,-9,-5$ |
| $B_Y,B_Z$ | $0,12,12,0,-12,-12$ |

For the spin-zero projector $\Pi_0$ all three have exactly the same variation,
$$
 \mathbf Q\widehat B_X=\mathbf Q\widehat B_Y=\mathbf Q\widehat B_Z
 =-32\hbar c_1\, S\,\Pi_0\operatorname{Tr}(X L_- L_+).
$$
The target is nonzero modulo all tree images and four-colour identities. The two differences give the two further primitive singlets per active flavour invisible in the undotted projection. The original three $V$ have coefficients $(-8,16,16)$, so inserting the bilinear changes the kernel. Simply substituting in a closed combination of the original columns would in general fail.
