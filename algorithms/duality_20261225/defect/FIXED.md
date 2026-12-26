# Screening from Young diagrams for every unitary charge

[Question](../YOUNG_TEST.md) · [Two lines](SCREENING.md) · [Contour terms](CUBIC.md) · [Independent enumeration](young.py)

Use the resolved fixed-point prescription of [Ito, Okuda and Taki](https://arxiv.org/abs/1111.4221), equations (5.6), (5.13), (5.21), (5.25), (5.27), (5.34), and the mass shift in (8.7). The result here concerns the meromorphic equator factors before a contour for the pole integrals is selected. It holds as a germ in the mass, beyond the second derivative.

Let $B$ be any dominant integral charge of $U(N)$. Subtract a common integer so that its smallest entry is zero. The column heights of its diagram are $d_l=\#\{i:B_i\ge l\}$ for $1\le l\le B_1$. At each $l$ choose a subset of $d_l$ colours. Let $v_i$ count the chosen occurrences of colour $i$. Each sequence with the prescribed $v$ gives exactly one fixed point. At a given pair of colours $i,j$ let $b_{ij}$ count the columns containing precisely one of them. Write $s=a_i-a_j$ in real sphere coordinates. The product of the one-loop and screening factors for this pair in this fixed point is
$$
 \left[
 \frac{\sinh\pi(s+m+i(v_i-v_j)/2)\sinh\pi(s-m+i(v_i-v_j)/2)}
      {\sinh^2\pi(s+i(v_i-v_j)/2)}
 \right]^{b_{ij}/2}.
 \tag{11}
$$
Take the branch equal to one at zero mass for generic $s$. Multiply over unordered pairs and **sum** over the sequences. Thus the massless multiplicities are those of a tensor product of exterior powers. At the second derivative each pair contributes $b_{ij}$ times $-\pi^2/\sinh^2(\pi s)$ for even difference and $\pi^2/\cosh^2(\pi s)$ for odd difference.

Only differences enter. For the traceless calculation subtract the mean of $B$ from both charges and discard the central Gaussian, as for the traceless specialization following (6.16). The common integer shift restores a determinant if required. This treatment fixes the convention in which each allowed magnetic fixed point contributes positively at zero mass. The phase and resolution issue is discussed after (6.11) and in section 9 of that paper.

## Occupied integers

For residual charges $v_i$ and Young diagrams $Y_i$ write $\lambda_{i,r}$ for row lengths continued by zeros. Use the occupied sites
$$
 X_i=\{v_i+\lambda_{i,r}-r+1:r\ge1\}.
$$
Let $z$ record the circle charge. Multiplying the box polynomial for colour $i$ in (5.13) by $z-1$ telescopes each row:
$$
 (z-1)\sum_{(r,c)\in Y_i} z^{v_i+c-r}
 =\sum_{\substack{r\ge1\\\mathrm{rows}}}
 \big[z^{v_i+\lambda_{i,r}-r+1}-z^{v_i-r+1}\big].
$$
Multiply (5.6) by $z/(z-1)$, using $(z+z^{-1}-2)z/(z-1)=z-1$. Expand $z/(z-1)$ towards negative powers. The result at every integer $l$ is
$$
 \#\{i:l\in X_i\}=\#\{i:B_i\ge l\}.
$$
Thus all nonpositive sites are filled by each colour. The positive sites are independent subsets of the stated sizes. The net excess over the occupied sites through zero in colour $i$ is $v_i$, by counting from a sufficiently negative cutoff. This also proves $0\le v_i\le B_1$. Conversely sort the chosen sites of colour $i$ in decreasing order followed by $0,-1,\ldots$. Subtract $v_i-r+1$ from the $r$th site. The result is a nonincreasing sequence of nonnegative row lengths eventually zero. This inverse proves the bijection without a multiplicity assumption.

## Selected boxes

The vacant sites of colour $j$ are the strictly increasing list $v_j+c-\lambda^t_{j,c}$ for $c\ge1$, where $\lambda^t$ is the transposed diagram. Indeed at such a site precisely $\lambda^t_{j,c}$ occupied rows lie above, and the gaps between consecutive vacant sites are filled by rows of length $c$.

For a box $(r,c)\in Y_i$ the arm and relative leg are $A=\lambda_{i,r}-c$ and $L=\lambda^t_{j,c}-r$. Condition (5.21) is
$$
 v_i-v_j+L+A+1=0
 \quad\Longleftrightarrow\quad
 x=v_i+\lambda_{i,r}-r+1=v_j+c-\lambda^t_{j,c}.
$$
At a site $x$ occupied by $i$ and vacant for $j$, the unique candidate column and the row length are
$$
 c=x-v_j+\#\{X_j>x\},\qquad
 \lambda_{i,r}=x-v_i+\#\{X_i>x\}.
$$
The notation $\#\{X_j>x\}$ counts elements of $X_j$ strictly above $x$. The condition $c\le\lambda_{i,r}$ therefore says the number of positive $i$ sites through $x$ minus the number of positive $j$ sites through $x$ is nonpositive. This is a step of $+1$ ending at a nonpositive difference. Interchanging the colours gives a step of $-1$ ending at a nonnegative difference.

Hence the selected triples in both orders count exactly the steps towards zero in the absolute difference. This walk starts at zero, takes $b_{ij}$ nonzero steps and ends at $|v_i-v_j|$ in absolute value. The number of triples is
$$
 \frac{b_{ij}-|v_i-v_j|}{2}.
$$

## Mass dependence and checks

Set the rotation parameter of (5.25), (5.27) to one, continue the Coulomb coordinates to $i a$ and use hypermultiplet argument $1/2+i m$ in (8.7). For each selected box the two sine ratios have offsets $(A-L+1)/2$ and $(A-L-1)/2$, differing by one. Their parity is fixed by $A-L+1=v_j-v_i-2L$. Thus one triple contributes exactly the bracket of (11). The one-loop factor (6.66) of [Gomis, Okuda and Pestun](https://arxiv.org/abs/1105.2568) adds exponent $|v_i-v_j|/2$. This proves (11).

For two defining columns, charge $2e_i$ has one path. At $e_i+e_j$ the two paths each have $b_{ij}=2$ although the net pairing is zero. This yields the extra squared elementary factor in (6.15) of Ito, Okuda and Taki. For a defining column paired with its conjugate, at zero traceless charge the omitted colour of the complementary column must equal the first colour. There are $N$ choices. Each pair is active twice for exactly two choices, giving coefficient four in the derivative, as in (6.13). At nonzero charge $e_i-e_j$ one path remains, giving exponent one for the $ij$ pair and one half for its other active pairs. These checks use the two independently localized screening expressions.

[young.py](young.py) solves the second-difference equation (5.6) for each residual charge, lists ordinary partitions in rectangles, retains tuples with the required box histogram and checks (5.21) on every box against every colour. It compares the **joint** histogram of exponents with an independent enumeration of paths, even when two paths to the same charge have different exponents. With the [listed cutoffs](checks.txt) there are 244 highest charges, 1,446 dominant residual tests, 49,292 fixed points, and 332,657 selected triples. Restoring the permutations of the residual charges gives 445,945 paths.
