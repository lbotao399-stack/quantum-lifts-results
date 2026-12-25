# Excited products for every simple algebra of rank at least two

[Result](README.md) · [Polynomial comparison](../root_collision_20261224/SLICE.md) · [Original transfer](../root_collision_20261224/TRANSFER.md) · [Derivative extension](JETS.md)

Fix a positive excitation $m$, set $b=6+2m$ and choose a simple root $\alpha$. Use $A$ for the Weyl-invariant first-scalar ring and $B$ for the scalar ring invariant just under the reflection in $H_\alpha=\ker\alpha$. Let $n$ be the number of positive roots and $a$ the number belonging to the orbit $\mathcal O$ of that wall. Write $R$ for the product of positive roots except $\alpha$ and $D=L_3L_2\Delta_{\mathcal O}$ for the [translated orbit invariant](../root_collision_20261224/TRANSFER.md#explicit-origins-of-the-polynomial-images) of length $2a$.

The source with shift $k$ and the next two orders have the same conventions as in the [rank-two calculation](PRODUCT.md). Put
$$
 K_\alpha=e(n-1)+4(a-1).
$$
The exponent $e$ in the last column suffices for every $m\ge1$.

| Type | Undressed pole $p_0$ | Primitive pole $p_1$ | $e$ |
|---|---:|---:|---:|
| Simply laced | $b$ | $b+3$ | $4b+4$ |
| $B,C,F_4$ | $2b-4$ | $2b$ | $6b-2$ |
| $G_2$ | $3b-6$ | $3b$ | $8b-4$ |

At $k=K_\alpha$ there is a polynomial product $D^2V$ with nonzero second image detected on this hyperplane, zero in the other orbit's detection. On these representatives the direct term is necessary for closure. There are independent second images also at every even increment of $k$. With $m=1$ this recovers the original transfer. The [rank-two construction](ORIGIN.md) gives much smaller bounds when it applies.

## Clearing the same two maps

1. Extend $O_m$ by the constant section of the [Levi slice](../root_collision_20261224/SLICE.md#the-second-map), with simple factor $\mathfrak{sl}_2$ and centre $H_\alpha$. The residual cost excluding the first flavour is $2b-4$. Every term has at least $b-2$ non-first slots by the second charge. The split defect starts at $b-1$. Thus $R^{b-2}$ clears the kernel, using the preserving split and successive subtraction. The first pole bound $p_0$ returns the corrected lift to the original scalar extension. It gives a class $\gamma$ over $B$ restricting to $R^{b-2+p_0}[O_m]$.
2. The first image of $D^2\gamma$ restricts to zero by the [excited-product count](PRODUCT.md#the-extra-terms-at-positive-excitation). Scalar factors in $B$ act by the product rule on Levi pages. After subtracting an extension of a block primitive the first-image kernel starts at $b-1$ non-first letters and has residual cost $2b$. Thus $R^{b+2}$ clears this kernel and $R^{p_1}$ returns the primitive. It follows that $R^{b+2+p_1}D^2\gamma$ survives the first differential.
3. For both poles use the [coroot-weight estimate](../root_collision_20261224/SLICE.md#denominators-of-the-first-map) with three slots lacking the first index and dotted orders $u=0,1$ respectively. For cost $P$ the simply laced bound is $\lfloor(P+3+2u+2)/2\rfloor$ since each of $x_{12},x_{13}$ has only one component of coroot weight two. The other bounds are $P$ and $\lfloor3P/2\rfloor$ by maximal adjoint weights. The even exponents in the table satisfy $e>2b+p_0+p_1$.

Take the finite scalar trace back to $A$ and choose a polynomial representative $V$ of
$$
 [V]=(1\otimes\operatorname{Tr}_{B/A})(R^{e-(b-2+p_0)}\gamma).
$$
Then $U=D^2V$ is first-closed on the classical page, since the additional exponent suffices in step 2 and the first differential is $A$-linear. All operations were on polynomial classes or flat extensions.

## The retained coefficient

Restrict to a wall, keep only central first scalars, and count the remaining simple letters. Before the two dressings no odd simple length smaller than $7+2m$ can occur in classical cohomology in this projection. Indeed a decrease by an even number $s>0$ would require a simple class at length $7+2m-s$ and total flavour degree $12+6m-s$. In the [complete block basis](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md) its graviton count $r$ and translation count $i$ would satisfy $2r=i-2s<0$. This argument concerns **odd** simple lengths. An even simple length need not be absent.

To read the required odd length in the trace, use its sum over wall choices. Terms not selecting the given wall carry a strictly positive residual power of $R$ after step 1, hence vanish on this wall as scalar coefficients. Pairing choices interchanged by the reflection makes each such coefficient divisible by the simple scalar square. This operation acts on the second tensor factor, the first consisting of original invariant classes. Therefore none of these terms contributes to simple length $7+2m$. The same reasoning rules out smaller odd lengths. On the selected wall the remaining normalizer choices agree by evenness of $e$ and inner action on the simple factor. The coefficient at length $7+2m$ is
$$
 |N_\alpha/W_L|\,(R|_{H_\alpha})^e [O_m],
$$
where $N_\alpha$ is the setwise stabilizer and $W_L$ is the wall reflection group. It vanishes on the other orbit in this coefficient extraction.

With no nonscalar central letters retained, the dressing has only even simple lengths and starts at least at length two on **any** wall. In fact the restriction before translating is a polynomial on the centre and the simple scalar square. Both translations must act on simple letters to pass the projection. At length two the selected wall gives $c_\alpha w$, where
$$
 c_\alpha=4\prod_{\substack{\beta\in\mathcal O^+\setminus\{\alpha\}\\\mathrm{other\ orbit\ roots}}}
       (\beta|_{H_\alpha})^2 .
$$
Consequently the image projected to undifferentiated central first scalars of degree $K_\alpha$ on the selected wall is exactly
$$
 |N_\alpha/W_L|\, (R|_{H_\alpha})^e c_\alpha^2\,
 d_2[((w_2)^1)^2O_m] .
$$
The scalar polynomial is nonzero. The simple image is nonzero after the full quotient. The other wall types give zero in this projection. The [same field-strength proof](PRODUCT.md#direct-contribution-and-numerical-detector) applies because of the displayed undressed coefficient and the generically regular gradient. Possible even simple lengths do not enter the odd projections.

## Extra scalar products

For the **dressed** input, whenever a projected term has only undifferentiated central scalars and fewer than $11+2m$ simple letters, its second image vanishes. Even simple lengths are completed in the block. For an odd simple length the loss $s$ is positive and even. Its total simple flavour degree is $20+6m-s$. The two grading equations give
$$
 2r=4-2s+i\le3 ,
$$
so $r\le1$. On these components only the completed threshold can survive $d_1$ by the first theorem. The first differential acts separately at fixed spectator monomial, so a cancellation with a different monomial cannot change this conclusion. This uses only total flavour degree and hence also holds for all rotated classes.

Multiplication by a product of completed scalar invariants therefore acts on the detected coefficient by its pure central part alone. Any contribution using a simple scalar would need a nonzero second image with fewer simple letters. This proves the statement at every even increment by the quadratic. It also gives a stronger dimension bound.

On each wall choose $r_0-1$ basic invariants with algebraically independent restrictions, where $r_0$ is the gauge rank. Such a selection exists because restriction of the finite Cartan quotient to the hyperplane is finite onto its image. Write $d_1',\ldots,d_{r_0-1}'$ for their degrees. Take these independently on each of the three flavours. Use six flavour directions given by the three unit vectors and their three pairwise sums. Their graviton squares are a basis, and each associated central prefactor is a nonzero polynomial. Over the central polynomial ring these six images are consequently independent. At level variable $J=j/2$ a coefficientwise lower bound for the rank from this orbit and excitation, including translations, is given by
$$
 \frac{6(1+z)^3 z^{20+6m+K_\alpha}}
 {\prod_{\substack{1\le i\le r_0-1\\\mathrm{selected\ generators}}}(1-z^{d_i'})^3}.
$$
The exponent of $z$ is $J$. Distinct excitations, translates and wall types add by the [same length and complement test](FLAVOUR.md#translations-and-addition-at-one-level). Choices of basic invariants can differ on different walls. No independence from the sharper rank-two construction at an overlapping level is asserted.
