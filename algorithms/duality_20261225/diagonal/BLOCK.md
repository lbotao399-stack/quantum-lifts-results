# The first corrected restriction on a two-colour block

[Three-colour application](README.md) · [Descent identity](DESCENT.md) · [Threshold](THRESHOLD.md) · [Exact calculation](check.py)

Use the [tower's tilded operators](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/README.md#the-primary) on the simple factor with $e,h,\mathrm f$ the matrices $E_{12},\operatorname{diag}(1,-1),E_{21}$. We write $\widetilde q_0,\widetilde q_1$ for its split and first fan. Coefficients at first order, including $\delta_1$ in this file, are read in the same tilded expansion. The [native two-loop detector](../../collision_multiplets_20261224/PRODUCT.md#direct-contribution-and-numerical-detector) uses the fundamental trace convention after conversion.

## Two charged letters

Write $x_J$ for a Taylor letter with increasing exterior subset $J$ and $x_J^h$ for its diagonal coefficient. The undotted field strength has $J=123$. Keep the constant ghost during the contraction. In [components.py](components.py) the three exterior indicators are the low bits and the dotted orders have weights $8,32$. The colours $h,e,\mathrm f$ add $0,64,128$ respectively. Terms in the integer tables are a coefficient followed by the sorted letters. An even number of exterior indices gives an odd letter.

Shift the diagonal scalar $x_j^h$ and let $T_k$ be the coefficient of the $k$th power of that shift. Let $A_j$ be the linear part of the shifted split. On a charged component of sign $\epsilon=1,-1$ for $e,\mathrm f$ respectively, and $j\in J$, it removes $j$ with coefficient
$$
 4\epsilon(-1)^{|J|+\#\{i\in J:i<j\}}.
$$
The reverse operation $H_j$ inserts $j$ when absent with the inverse coefficient evaluated on the enlarged set and a further factor $1/2$. Both operations act by graded derivations, trivially on neutral letters. On lists with two charged letters $\{A_j,H_j\}=1$.

The [constant-term construction](../../centralizer_20261222/CHAIN.md#solving-the-map-equation) in these coordinates reads
$$
 \delta_1 z =
 \sum_{\substack{k\ge1\\\text{scalar shift powers}}}
 (-1)^k\delta_0\widetilde q_1 H_j
 (\widetilde q_0 H_j)^{k-1}T_k z .
$$
Indeed the first inverse-shift coefficient composed with $A_j$ must be $-\delta_0\widetilde q_1$. Each subsequent coefficient cancels the preceding one composed with $\widetilde q_0$. This is the contraction on map kernels written on the input. Pure diagonal lists are assigned zero. The split preserves or increases the number of charged letters. The inverse preserves it, and the final fan can absorb only two. On an invariant of weight zero only the component with exactly one $e$ and one $\mathrm f$ can contribute. Between splits it is therefore enough to retain exactly that component.

The component check expands the full classical bracket. For the undotted first fan it differentiates two letters, using the complementary exterior sets and both dotted orientations. The colour tensor for ordered input labels $i,j$ and output labels $k,l$ is $\delta^i_l\delta^j_k-g^{ij}g_{kl}$ with $g$ equal to minus twice the fundamental trace. The two orders carry the fan factor $1/2$ each. These are the [component rules](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/n4su2.py) with endpoint moment one.

## The cancellation

Here work in the original flavour frame of the [block primitive](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/dressing.md#a-polynomial-primitive), with $w=(w_2)^3$. A cyclic rotation restores $w=(w_2)^1$ in the three-colour problem. Write $L_i$ for the odd translation appending index $i$, $T=L_3 L_2 L_1$ and $Z=T O_m$. The identical letters in an exterior set give zero. All $L_i$ kill $w$.

For $V=w^2O_m$, the equation for $TV=w^2 Z$ is solved by taking the first coefficient of the marked product of the two gravitons and $Z$ and subtracting the published $P_m$. Indeed $\widetilde q_0 P_m=w^2\widetilde q_1 Z$ and the marked product obeys the chain identity. The [first-order restriction identity](DESCENT.md#the-class-in-the-preceding-diagonal) and $\delta_0 Z=0$ give the combined value
$$
 (\delta_0 w)^2\delta_1 Z-\delta_0 P_m .
$$

Only nine terms of the 117 in $O_0$ have the two required charged letters, with 48 after $T$. At $m\ge1$ the two other summands of [the primary](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/README.md#the-primary) contain seven and nine undotted two-index fermions before translation. At most three of these can be diagonal. Translation preserves colour. In the remaining summand the field-strength square contributes just $4(x_{123}^h)^2$ per power. An undifferentiated diagonal field strength is a spectator here. The shift does not delete it, splitting it creates two additional charges, and a fan hitting it cannot remove both charged letters.

The [pinned decoder](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/dressing.py) gives 3,774 basis vectors and five binomial coefficient columns in [the table](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/primitive.tsv). On the Cartan those columns have respectively $74,0,0,0,0$ nonzero monomials. [primitive.txt](primitive.txt) restores the field-strength powers at $m=1$ and applies the prescribed factor $4/145675530$. Thus for both polynomials at arbitrary $m$ the entire change from $m=1$ is multiplication by $4^{m-1}(x_{123}^h)^{2m-2}$. At $m=1$ the corrected restriction of $Z$ has 63 terms. For **each** of the three separating scalar choices the product has 74 terms and agrees coefficient by coefficient with the decoded primitive. Hence the displayed difference is zero for every $m$.

## Undoing the odd translations

Use the [lowering derivations](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/dressing.md) $K_i$ removing index $i$ with the reverse exterior sign and coefficient equal to the total Taylor degree minus one. They anticommute with the split, and on undotted inputs with the first fan. Thus applying them to the leading term and to its first correction preserves the first equation.

For the preceding choice of $TV$ we also need the equality
$$
 \delta_1 B(TV)=B\delta_1(TV),
 \qquad B=K_i\ \text{or}\ K_3K_2K_1 .
$$
This is checked on these inputs only. The two-charge part is $4^m(x_{123}^h)^{2m}$ times a fixed 52-term polynomial. At most three lowerings can hit the indicated diagonal powers. Grouping by the number of distinct copies hit gives falling factorials of $2m$ of degree at most three. The untouched copies factor through $\delta_1$ by the spectator argument. After cancelling $4^m(x_{123}^h)^{2m}$ in the Laurent polynomial ring in that variable, both sides are polynomials in $m$ of degree at most three. [check.py](check.py) verifies equality at $1,2,3,4$. The inclusion into this ring is injective, since the inverted letter is an independent even variable. No division by a field is needed in a solution. It follows that these lowered inputs also have zero combined Cartan value for a choice of first correction.

For clarity distinguish the following two steps in classical cohomology. Write $F$ for the defining flavour triplet. At fixed length $7+2(m+2)$ a block basis term has excitation $m'$, $m+2-m'$ gravitons and $i$ translations. Its total exterior degree is $12+4(m+2)+2m'+i$ by the [odd basis](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md).

* For a single lowering of $TV$, $2m'+i=2m+2$. The option $m'=m+1,i=0$ has only one graviton and is excluded by injectivity of $d_1$ there. The other option consists of the double translates of $V$ and its flavour rotations. All these double translates are obtained. Indeed $L_j K_i TV=(\delta^j_i\deg_\theta-E^j{}_i)TV$, with $E^j{}_i$ replacing flavour $i$ by $j$. Strip the determinant of power $b+1$ from the top and write its graviton polynomials as quadratics in three flavour variables $x_i$. Applying all $L_j$ to a sum of the single lowerings with polynomials $v_i$ gives in component $j$
$$
 (2b+4)v_j-x_j\sum_{\substack{i=1,2,3\\\mathrm{flavours}}}\partial_i v_i .
$$
The second operator squares to four times itself by Euler's identity on linear polynomials. Both possible eigenvalues of the difference are nonzero. This gives all 18 double translates, with zero combined value modulo classical restrictions.
* For three lowerings $2m'+i=2m$. The [translation anticommutator](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/dressing.md) gives $-(2b+4)(2b+3)(2b)V$ plus terms with $m'=m-1$, three gravitons and two translations. The minus sign comes from reversing the three translations in $T$. The four checked top coefficients are $-6080,-11040,-18144,-27776$. At $m\ge2$ every extra term is a double translate from the first step at $m-1$ times a graviton. The first-order product identity gives zero combined value modulo classical restrictions for these terms because their ordinary diagonal is zero. At $m=1$ the extra terms are translated threshold products. After adjoining $t^9$ they are covered by the [90-input calculation](DESCENT.md#the-90-threshold-inputs).

An ordinary classical boundary changes the combined value by zero with the induced change of first correction. This proves the required obstruction vanishes for the **original** $t^k w^2 O_m$ at every positive excitation for $k=2b-7$. For $k=2b-8$ the [additional correction](SHORT.md) supplies the required threshold calculation.
