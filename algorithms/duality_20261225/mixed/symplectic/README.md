# The symplectic product line over the rationals

[Algebra criterion](../RIGID.md) · [Coordinates](../line/README.md) · [First action](ACTION.md) · [Trace computation](TRACE.md) · [Replay](checks.txt)

For $Sp(4)=USp(8)$ the fifteen components of the first primitive times the quadratic which enter the marked span have multiplicity line
$$
\mathbb Q(940,-609)
$$
in the two [specified coordinates](../line/basis.txt) at level 34. The statement uses the ordered relative complex over the Laurent field in the loop parameter. All column operations below are rational. The [seven finite-field solves](../line/README.md) motivated the linear functional and are independent checks.

## A test on the connecting image

Write $C$ for the universal trace complex and $I$ for its ideal of finite identities. Capital letters $A,B,\ldots$ in a diagram denote transposed Taylor row lengths $1,2,\ldots$, and the subscript counts letters. The two variables $x,y$ in this paragraph are the coordinates of a marked expression in the kernel of the four-plane symbol, modulo the 131 common relations. Use the stable dual
$$
\varphi(x,y)=609x+940y.
$$
The [extension](TRACE.md) of this functional to the universal complex is a cocycle for the transpose of the classical split $Q_0$. Restrict that cocycle to $I$.

Let $R$ be the [connecting image](../line/README.md#the-two-linear-systems) of the primitive at $EBBBB_{12}$. For the quadratic scalar $L$ take the $EDBBB_{14}$ projection of $LR$. There is a closed identity $W$ at $FECB_{14}$ with
$$
[Q_1 W]=[LR].
$$
Here $Q_1$ is the first quantum coefficient, and brackets denote classical cohomology. Indeed the [two simple zeros](../../../so9_odd_20261222/symplectic/README.md#two-simple-zeros) exhaust the target kernel of the universal map. The first nonzero coefficient of the marked expression for $W$ gives the product up to a common nonzero scalar. The diagonal kernel at $FECB$ has dimension $133$, with the 131 constant relations precisely the freedom in this choice.

We construct a functional $X$ on the target satisfying
$$
\langle X,LR\rangle=0,\qquad
[Q_1^* X]=c[\varphi|_I],\qquad c\ne0 .
$$
The star denotes transpose. Pairing with $W$ gives $609x+940y=0$. The [three-plane test](../README.md#the-remaining-fifteen-products-are-nonzero) proves the mixed column nonzero. This determines its line.

## Vanishing on the product

Use the [endpoint resolution](../../../sp3_window_20261221/RESOLUTION.md) with the [rank-four bounds](../../../so9_odd_20261222/symplectic/RANKS.md). The dual differential is
$$
D=\mu+\delta+T .
$$
The join $\mu$ combines successive exterior packets. In the first presentation $F_5^p$ the cut $\delta$ opens an ordinary symmetric edge into one even end $x$ and one odd end $\beta$, adding both orders. There are $10+p$ even ends and $p$ odd ends. Divide by the image of the odd substitution $U:x\mapsto\beta$. The anticommutator with the reverse substitution is the total number of ends, so vanishing modulo $U$ is tested by applying $U$. The [crossing](TRACE.md#the-two-pair-coefficients) $T$ goes to the second presentation $G^{p-1}$. In the total complex $G^p$ is placed in degree $p+2$.

The [25 polarization rows](polarizations.json) specify two integral vectors. Each row lists their coefficients, then the path factors (length and kind), then the columns of alternating slot labels. In a factor, $A$ is an $xx$ path, $B$ an $x\beta$ path and $L$ a circle. Each column of height $k$ alternates labels $1,\ldots,k$ among the indicated factors, numbered from zero. Symmetrize the slots of each factor. Divide the resulting polynomial by the positive gcd of its coefficients before applying the two column weights. [cycles.py](cycles.py) checks the weight $(5,4,2,2,2)$, the four simple raising equations, and $U\delta=0$ on each vector. Symmetric paths of singles are join closed. Crossing would require at least seven singleton paths in fifteen slots on eleven paths. A singleton is alternating in its two auxiliary ends, hence a scalar under the auxiliary $SL_2$. Seven such factors force first row at least seven, which excludes $EDBBB$.

Use the first vector for $X$. Multiplication by the quadratic is dual to [deleting an unmarked quadratic circle](../../../so11_window_20261220/RANKS.md#stable-proper-and-derivative-quotients), counting every occurrence. Delete the circle with both entries 2, leaving weight $(5,2,2,2,2)$. For the Taylor operation $E_{ij}$ replacing a label $j$ by $i$ at each possible position, put
$$
\mathcal L=\sum_{\substack{i<j\\\text{Taylor labels}}} E_{ji}E_{ij}.
$$
The deletion $v$ has 2,057 terms. Direct substitution gives
$$
(\mathcal L-10)(\mathcal L-2)(\mathcal L-4)v=0 .
$$
The orthogonal projection to highest vectors kills $\mathcal L$, since $E_{ji}$ is adjoint to $E_{ij}$ in the unitary tensor form. The polynomial has constant term $-80$. Therefore the highest projection of $v$ is zero. This tests the entire required coupling. The horizontal pair from $EBBBB$ to $EDBBB$ has multiplicity one, and the coefficient on the lower highest vector times two entries in row 2 is nonzero by the horizontal-strip inclusion.

## The nonzero comparison

[The first calculation](ACTION.md) computes the images of the two integral vectors. [The second](TRACE.md) starts from the trace test alone. Both reduce to polynomials on five binary quadratics after removing the six identical singleton factors. On the two monomials specified there the output is

| Input | First coefficient | Second coefficient |
|---|---:|---:|
| $X$ | $-2688$ | $5376$ |
| Second cycle | $32$ | $128$ |
| Integral trace test, with overall sign as in the code | $-203019980800$ | $406039961600$ |

The first two rows give determinant $-516096$. For the line test [verify.py](verify.py) compares the **whole** first and third polynomials, including absence of any additional term. Both have 122 nonzero coefficients. Their ratio in the calculation is $3/226584800$. Overall factors from dual word conventions, the primitive and the trace chart have no effect on the vanishing test.

Run in this directory with the [window dependencies](../../window/CHECKS.md) and NumPy.

~~~sh
set -eo pipefail
python3 -Bu verify.py | diff -u checks.txt -
~~~

This rebuilds the trace tests in a temporary directory, checks the two columns of the chart and performs the open calculations. There is no stored split matrix or precomputed solution to the product equations.
