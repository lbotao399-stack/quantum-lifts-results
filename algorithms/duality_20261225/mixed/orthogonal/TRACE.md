# Restricting the stable functional to ten marked edges

[Line proof](README.md) · [Stable chart](../symplectic/TRACE.md#the-stable-functional) · [Word calculation](traces.py) · [Rational checks](verify.py)

## A representative commuting with scalar deletion

At $FECB_{14}$ use the same integral stable functional as for $Sp(4)$. The rational row $609x+940y$ on the two multiplicity coordinates is multiplied by $1227584189056942080000/29$ in the [specified pairing](../symplectic/TRACE.md#the-stable-functional). On 322 universal recipes the only profile needed is three quadratics and two quartics. The replay reconstructs the 139 basis vectors of that profile, with 44,918 monomials and Gram rank 139. The stable dual has 44,762 terms. All 518 profile readings are checked. Every word is a graded symmetric average of singles and two exterior pairs in total. Hence the stable representative is closed for the join $\mu$.

Use a marking variable $t$ and on each circle of length $k$ substitute $e+t[z,z]$ on every edge $e$. At $j>0$ marked edges take $j$ ordered nonempty intervals, with multiplier $k/j$. Choosing the first cut gives $k$ starts and counts each choice of cuts $j$ times. Insert the skew bracket at each mark. Average the original packets with the sign of permuting their odd packets. Write $R$ for this series on one circle. With $\delta e=[z,\xi]+[\xi,z]$ and $Uz=\xi$ the differential on the series is
$$
 D'=\mu+\delta',\qquad \delta'=\delta-t^{-1}U .
$$
Indeed $U[z,z]$ is the cut of the corresponding ordinary edge, so $\delta'R=0$. At $t^{10}$ a $D'$ boundary is a boundary for $D=\mu+\delta$ modulo the image of $U$.

Leave all scalar series unchanged. On a circle with one or two doubles write $R_0$ for the term with no marks. On positive powers construct $H_0$ with $\mu H_0=R-R_0$. In the interval containing the distinguished first double, replace it by its two singles in their antisymmetric half-difference. The first single occupies the original position and the second occupies each strictly later position, including the new end. Pass the earlier odd packets with sign. The joins with intervening singles cancel pairwise under symmetrization. [traces.py](traces.py) checks $\mu H_0=R-R_0$ on the labelled words at every mark count, including reversal. Denote the corrected series by
$$
 R'=R-D'H_0=R_0-\delta'H_0.
$$
With one double its positive part consists of symmetric paths. With two doubles the positive part has one double and zero join. Use the [open homotopy](ACTION.md#inverting-the-join-on-the-double) to take a further preimage $K$ of that part. Replace $R'$ by $R'-D'K$. In the symmetric projection the $U$ term on $K$ vanishes since the expansion of the double has mean zero and $U$ acts only on ends. Thus the positive terms are $\operatorname{Sym}\delta H(\delta'H_0)$ at the positive powers. Antisymmetrize between the two initial doubles, with the normalization $1/2$.

The coefficient at zero for a positive circle means the **entire corrected circle**, including its open additions. Products use the graded Leibniz rule. For example with two one-double circles in order and a tilde on the second, the primitive for the difference is $H_0\widetilde R-R'\widetilde H_0$. With a single two-double circle use $H_0+K$. Multiply by all untouched scalar series. These formulas define $B_{\rm mark}$ by taking the coefficient of $t^{10}$. They commute with deletion of an unmarked scalar quadratic. No homotopy acts on the scalar factors, and no new scalar circle is made in any positive correction. They are Taylor-equivariant, so vanishing of the [projected deletion on the original cochain](SECTION.md#deleting-the-quadratic) implies vanishing on the entire corresponding primitive. This holds separately at each resolution degree.

## The one-hook differential

Expand the coefficient of $t^{10}$ after the substitutions. Keep each unmarked corrected positive circle as a formal factor. Terms of unmarked excess two vanish separately in the sum, both for two doubles together and for two one-double factors. There remain a purely open and scalar term $z$ and a one-hook term $hT$, where $T$ denotes the corrected circle with one double. To remove a common factor the program multiplies both by $9/16$ and checks that the resulting coefficients are integral. Thus
$$
 \operatorname{mark}\varphi=D B_{\rm mark}+\frac{16}{9}(z+hT).
$$
The notation includes sums over the various hook labels. The open coefficient of $T$ precedes $T$ in the graded product.

For the length-$k$ hook, the $k-1$ symmetric singles $u$ and exterior pair $v\wedge w$ are projected to
$$
 uv\otimes w-uw\otimes v .
$$
The result is in the kernel of total symmetrization. Conversely send a symmetric product of $k$ slots tensored with one further slot to the sum of the $k$ possible extractions of one slot wedged with that further slot, divided by $k+1$. The composite on the kernel is the identity by subtracting total symmetrization. The program checks that unprojecting the actual polynomial recovers every original one-double coefficient. Consequently there is no discarded component with a nonzero open correction. This is important for comparing cochains.

Write $f=DT$. From $D'R'=0$ in power zero, $f=U[t^1]R'$. The program applies this rule on labelled words before coupling the hook slots. It then tests the second certificate $W_{\rm hook}$ of [the data file](vectors.txt.gz) by total symmetrization, the four reverse shifts and the equations
$$
 \delta W_{\rm hook}=h\pmod U,\qquad
 L^*W_{\rm hook}=0\quad\text{at }FCCB .
$$
The certificate is even, and its coefficient on the open part uses only symmetric singles and scalar circles. Therefore
$$
 D(W_{\rm hook}T)=hT+W_{\rm hook} f .
$$

## The complete rational equality

In [the singleton section](SECTION.md), the open part $z$ has 89,369 monomials and the one-hook part 4,483. Form the projected representative of $z-W_{\rm hook}f$. It has 99,107 terms. On the first-action side the [independent contraction](ACTION.md) gives 55,276 terms before the scalar shift projector and 70,806 after it. Check the weights, all raising and reverse equations and cut closure of both projected sides. For the last vector $V$ the cut has 100,353 terms. On the union of all supports, with the actual denominators restored, [verify.py](verify.py) checks
$$
 z-W_{\rm hook} f-\frac{21242325}{22}JY-\delta V=0\pmod U .
$$
Since $\mu V=0$, this is exactly the boundary needed in the line proof. The vectors supply preimages only. No assertion about the rank of the system used to find them enters this test.
