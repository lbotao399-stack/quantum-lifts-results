# Diagonal tests at the lower degrees

[Result](README.md) · [Comparison at the origin](ORIGIN.md) · [Matrices](walls.py)

Use the [diagonal quotient of the three-colour comparison](../su3_collision_20261224/WALLS.md#what-needs-to-be-lifted). The diagonal plane has coordinates $t,a$ for entries $t+a,t-a,-2t$. Write $W=S_3$ and let $W'$ exchange the first two entries. We need to span the $W'$-invariant polynomials by $W$ invariants and restrictions of completed block products. The total space of diagonal jets is denoted by $H$. In the table the charges besides the first are $(8-u,8-u;u,u)$, and $h=Y-\theta_1$ counts letters without the first flavour. Each entry lists the two smallest lengths of opposite parity. All larger lengths are included.

| Space | $u,h$ | Lengths $Y$ | Scope |
|---|---|---|---|
| Preceding the source | $0,2$ | 23,24 | full |
| Source | $0,3$ | 24,25 | full |
| Preceding the first image | $1,3$ | 23,24 | right-spin zero |
| Preceding the first image | $1,3$ | 24,25 | full |
| Preceding the second image | $2,3$ | 28,29 | full |

## Leading diagonal products

Filter in increasing number $n$ of letters other than $\Phi$. For the fixed list of these letters, write $D=Y-n$ for scalar degree, $d$ for the exponent of $a$, and $m$ for the number of the $n$ letters in the traceless diagonal component. The other components are central. A row is $W'$ invariant when $d+m$ is even.

For $d\ge m$ the [quadratic translation construction](../su3_collision_20261224/WALLS.md#what-needs-to-be-lifted) matches the row up to terms with larger $n$. It pairs one $a$ with each traceless factor, uses the block scalar square for the remaining pairs of $a$'s and keeps all central letters free. A **pair** of traceless factors matched directly saves two powers of $a$. With $l$ disjoint pairs we only need $d\ge m-2l$.

Here the label `2` denotes $x_2$, `13` denotes $x_{13}$ and a dot sign alone denotes a first derivative of the ghost. Call `2,3,+,-` singletons. All products below use the traceless two-colour trace. Each starting pair of singletons is closed by the split, the single-fan degree test and the input count. All its simultaneous odd translations $L_i$ and dotted derivatives remain closed. Their marked products have the required leading terms.

* Pair any two singletons. An odd repeat in the same diagonal component already vanishes.
* Pair $x_i$ for $i=2,3$ with $x_{1i}$ or $x_{23}$ by translating $\operatorname{tr}(x_i^2)$. To pair it with $x_{123}$ use the two remaining translations. The other term contains $x_{1i}x_{23}$ and has fewer singletons.
* Pair a dotted singleton $\lambda_\pm$ with $x_{1i}$ by $L_1\operatorname{tr}(\lambda_\pm x_i)$. The other term pairs $x_i$ with a first derivative of $\Phi$. This preserves the singleton count and reduces the number of dotted singletons.

In each case the coefficient of the indicated term is nonzero by the product rule. Signs and nonzero trace factors can be divided out. At fixed $n$ these replacements are triangular in decreasing singleton count and then decreasing dotted singleton count.

## Weyl matrices

Each even species with multiplicity $s$ contributes $\operatorname{Sym}^s$ of the plane. A single odd species contributes the plane and two copies contribute its determinant, with one traceless factor. No third copy is possible. For an initial smaller calculation separate the $b$ singleton slots from the rest. Polarize each group. The two tensor powers split into products
$$
 \operatorname{Sym}^{b-2i}\otimes\operatorname{Sym}^{n-b-2j}\otimes\det^{i+j}.
$$
Each repeated odd nonsingleton forces a determinant in the second group. Symmetric and exterior projections only remove summands or multiplicities. The splitting preserves the number of traceless factors in either group. If $v,w$ are the traceless counts in the symmetric powers, then the singleton group has $v+i$ traceless factors, and the others have $w+j$. Pairing singletons only leaves rows
$$
 d+v+w+i+j\ \text{even},\qquad d<w+j+((v+i)\bmod 2).
$$
When $Y\ge3n-i-j-4$ and $D\ge n-2i-2j$, the [graph interpolation proof](../su3_collision_20261224/WALLS.md#simultaneous-interpolation) already covers the summand, by decomposing the two symmetric powers together. Additional determinants only improve the estimate.

For all other tests the first symmetric power in the matrix is the degree $D$ in $\Phi$. The remaining powers are either the two groups or the actual species. On each plane choose eigenvectors $t\pm c a$ of a three-cycle with $c^2=-1/3$. Reflection exchanges them. In a power of degree $s$ let $x$ count the minus eigenvector and $y$ the traceless factors. Ignoring the common nonzero factor $c^y$ on the row, the coefficient is
$$
 [z^y]\,(1+z)^{s-x}(1-z)^x .
$$
Multiply across powers. Retain columns whose combined eigenvalue is one, so twice the total minus count minus total symmetric degree is divisible by three. Keep a single representative from each complementary pair of columns. The two-element average has the same values on invariant rows, including the determinant signs. These are exactly the rows of the $W$ projection under consideration.

Check full row rank after removing rows supplied by products. A full minor modulo the prime $1000003$ certifies the corresponding integer minor is nonzero in characteristic zero. If the singleton test does not certify the rank, return to the actual species and allow all three kinds of pairs. For each monomial the code determines the largest disjoint matching by removing all choices of its next pair. The retained rows are precisely $0\le d<m-2l$ of the required parity.

## The last thirteen lists

At $u=1,h=3,Y=23$ the preceding test leaves thirteen lists. Use two more observations **only** in this test.

1. For opposite dots $\sigma,\tau$, pair $\partial_\sigma x_i$ with $\partial_\tau x_j$, where $i=2,3$ and $j=1,2,3$. The term occurs in $\partial_\sigma L_j\operatorname{tr}(x_i\lambda_\tau)$. Every other term has either both dots on one letter or a derivative of a two-index fermion. For $i=j$ the repeat of an odd slot gives zero in the corresponding terms. None of these remainders contains two separately differentiated scalars. The earlier replacements cannot increase the number of differentiated scalars plus dotted singletons, and cannot remove a two-index differentiated fermion or a doubly differentiated letter. More precisely, first process lists without either of these two exceptional species, then lists with them. At fixed $n$ the original three pair rules never change whether such a species is present. The new rule strictly passes to the second group. Inside the groups use the same singleton ordering. This proves triangularity also in products of pairs.
2. If both dots are on separate first scalars and their two diagonal components agree, the monomial is symmetric under exchange of the dots. Its projection on the right-spin singlet is zero since the determinant has sign minus under that exchange. Such rows may be removed. The $W$ and block product spans are stable under right rotations. After the elimination project the entire equality onto the singlet. This does not impose any condition on nonsinglet corrections elsewhere.

All thirteen refined systems have full row rank. As an independent rational check, use the original three-cycle
$$
 R(t,a)=\big(-(t+a)/2,(3t-a)/2\big)
$$
on every plane. On $W'$-invariant inputs average $1+R+R^2$ and retain the required $W'$ rows. The last two terms agree on those rows. After clearing denominators the resulting matrices have all 1,072 rows independent over $\mathbb Q$. This uses neither a cube root of unity nor a modular rank in the second check.

## Higher degrees

At all base lengths $D\ge n-2$. The largest possible missing exponent is $m-2\le n-2$. At degree $D+2$ the list of missing rows is therefore unchanged. Multiplying by $p=3t^2+a^2$ preserves both available spans and acts triangularly on these rows with diagonal three. For a fixed species and fixed traceless positions raising the exponent by two cannot change an already available row into a missing one. The statement also holds after removing the dot-symmetric rows. This proves extension by steps of two and the table.
