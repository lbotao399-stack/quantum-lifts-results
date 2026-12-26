# One discriminant does not kill the level-38 generator

[The fifteen-plet](FIFTEEN.md) · [Choice at 50](../SEARCH50.md) · [Product paths](words/OEE18.txt) · [Replay](discriminant.py) · [Ranks](discriminant.txt)

In the ordered relative complex of $SU(3)$, take the negative charge-conjugation component with twelve letters and flavour highest weight $(9,5,5)$. Write $x$ for the [fixed generator](IEE.cycle.gz) lifted by the [unit minors](FIFTEEN.md#five-classical-copies-and-four-proper-products). For the undifferentiated first scalar $\Phi=\phi^1(0)$ let $\Delta$ be its characteristic-polynomial discriminant. In classical cohomology,
$$
[\Delta x]\ne0,\qquad
\min\{k\geq 0:[\Delta^k x]=0\}\geq 2 .
$$
The [later block calculation](../../duality_20261225/diagonal/FIFTEEN.md) proves that the minimum is two for the saved class and can be reduced to one by adding proper products.

## Two injections at level 50

Take transposed Taylor rows $A=1,B=2,\ldots$. From the five copies at IEE the two degree-six scalar multiplications land in the same negative sector OEE with eighteen letters. In dotted-first order the final charges are $(0,0;15,5,5)$, giving level $2(15+5+5)=50$. With $Y$ denoting the letter count, the [signed split](../../su3_window_20261221/level36/RANKS.md#minors-and-upper-bounds) at 251 gives these ranks.

| $Y$ | Cochains | Incoming | Outgoing | Difference | Diagonal minor |
|---:|---:|---:|---:|---:|---:|
| 15 | 2,604 | 0 | 2,593 | 11 | 11 |
| 16 | 17,388 | 2,593 | 14,795 | 0 | 0 |
| 17 | 60,950 | 14,795 | 46,108 | 47 | 47 |
| 18 | 128,831 | 46,108 | 82,717 | 6 | 0 |
| 19 | 176,694 | 82,717 | 93,973 | 4 | 4 |

At lengths seventeen and nineteen the [Cartan product](../../frontier_20261220/cartan.py) lower bounds equal the upper bounds from the two split minors. Hence the two ranks incident to eighteen are exact over the rationals, with unit minors over the local ring at 251. The same argument at [IEE](FIFTEEN.md) gives $23\,332-7\,204-16\,123=5$. Thus both cohomologies have bases lifting the modular bases. Choose centred free coordinates and solve the same pivot equations. All omitted equations follow from the ranks.

On these five cycles compute the [two routes](words.cpp) in order,
$$
\begin{aligned}
\mathrm{IEE}&\longrightarrow\mathrm{KEE}\longrightarrow\mathrm{MEE}\longrightarrow\mathrm{OEE},\\
\mathrm{IEE}&\longrightarrow\mathrm{LEE}\longrightarrow\mathrm{OEE}.
\end{aligned}
$$
The first route multiplies three times by the quadratic, the second twice by the cubic. Each step adds the full horizontal strip in the first row. On a highest vector this is multiplication by the first-flavour scalar trace up to a nonzero scalar common to all five columns. No branch adding a lower box can contribute. The two path normalizations can differ.

The split kills all ten outputs on $176\,694$ equations per column. Adjoin them to the incoming split. After dropping the $14\,795$ preceding pivots the augmented rank and nullity satisfy
$$
14\,795+46\,114+51=60\,950+10.
$$
Check the kernel on all $128\,831$ rows and project its columns onto the ten input coefficients. This gives exactly the relations among the products modulo boundaries. Its dimension is $51-47=4$. In reduced row form, the nonzero rows modulo 251 are
$$
(B\mid 209 B),\qquad
B=\begin{pmatrix}
1&0&0&0&0\\
0&1&0&0&121\\
0&0&1&0&168\\
0&0&0&1&134
\end{pmatrix}.
$$
Both halves have rank four. No nonzero relation is supported on either family alone. Each family therefore has rank five, and together they have rank six. By the exact boundary ranks and the upper bound six these conclusions lift over the rationals. The intersection of their images has dimension $5+5-6=4$. The coefficient $209$ only describes the modular relation space.

## The generator and the discriminant

To locate the fixed generator among the five input cycles, append the [five proper columns and the saved cycle](ancestor.cpp) to those cycles. In the IEE split at eleven letters the ranks satisfy
$$
1\,649+7\,209+11=8\,858+11 .
$$
The eleven solutions satisfy all $23\,332$ equations. Their projection to the eleven appended positions has rank six, with rank six on the last six positions. Solving for the marked columns gives their coordinates in the first five cycles. The row $(0,130,83,117,1)$ annihilates the rows of $B$ modulo 251. Its values on the six marked columns, in the [original order](FIFTEEN.md#five-classical-copies-and-four-proper-products), are

| HEE | First IED | Second IED | GEE | HED | Saved cycle |
|---:|---:|---:|---:|---:|---:|
| 0 | 104 | 0 | 137 | 237 | 170 |

In particular $170\ne0$. Applying the row separately to both halves of a relation proves independence of the two products of $x$. Appending the corresponding two coefficient vectors to the four relation rows also gives rank six. Independence lifts by the same unit-minor argument. It also holds for the three proper columns with nonzero values. Neither of the modular zeros asserts a rational dependence.

For traceless $\Phi$ in the defining representation, the characteristic polynomial in $z$ and its discriminant are
$$
\begin{aligned}
\det(z-\Phi)&=z^3-\tfrac12\operatorname{tr}(\Phi^2)z-\tfrac13\operatorname{tr}(\Phi^3),\\
\Delta&=\tfrac12\big(\operatorname{tr}(\Phi^2)\big)^3-3\big(\operatorname{tr}(\Phi^3)\big)^2 .
\end{aligned}
$$
Independence rules out cancellation for this linear combination in any nonzero normalization of the two paths. The class $x$ restricts to zero on the Cartan since twelve Cartan letters give positive sign. The [classical discriminant identity](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) gives $[\Delta^k x]=0$ for some $k$, proving the lower bound on the exponent.

## Consequence for the second differential

All five IEE classes have [formal closed lifts](FIFTEEN.md#the-two-remaining-pages). The scalar traces do too. Their products span all six OEE copies, so every outgoing perturbative map there vanishes. There is no incoming positive-order map at an undotted top. The six copies account for $6(15-5+1)(15-5+2)/2=396$ surviving flavour components. These are products of lower survivors. No identification with a finite-coupling physical multiplication is used.

## Replay

Use the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce) with assertions enabled.

~~~sh
python3 -Bu algorithms/su_obstructions_20261223/transfer/discriminant.py
~~~

Pass `--work PATH` with a new directory to keep the signed tables, kernels and intermediate ranks. The [record](discriminant.txt) lists the three input hashes and the projected rank tests.
