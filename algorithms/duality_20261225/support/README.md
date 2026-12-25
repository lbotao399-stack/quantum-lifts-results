# The primitive is supported at scalar collisions

[Prediction](../RESTRICTION_TEST.md) · [Spectrum and products](../window/README.md) · [Polynomial restriction on all classes](../../so_sp_product_map_20261221/LOCALIZATION.md#a-global-restriction-and-its-support) · [Numerical checks](checks.txt)

Take $SO(2r+1)$ and $Sp(r)=USp(2r)$, $r\ge3$, in the ordered relative theory. A **marked** class is a polynomial in protected single traces and their Taylor translates, evaluated with the quantum product. Remove state torsion, meaning classes killed by a power of the loop parameter $\hbar$. Retain the regular power-series lattice.

At level $4r+14$ the primitive quotient has a single compact highest copy with conserved charges $(2r-1,4,4)$, $2J_L=2$ and $J_R=0$. On each side it has a homogeneous regular representative **class** whose polynomial Cartan restriction is identically zero. Fixing the generator in the quotient and using the native order specified below fixes that lift. Consequently it is killed by some positive power of the scalar discriminant in every scalar direction. The conclusion also holds after inverting $\hbar$. It concerns the support of the class over the scalar base. It does not give a physical instanton amplitude.

The transposed Taylor diagrams with their letter numbers are
$$
 SO(2r+1):\ (2r-2,3,3,2)_{2r+4},
 \qquad Sp(r):\ (2r-3,2,2,2,2)_{2r+3}.
$$
The simultaneous sign reversal of every plane kills the symplectic restriction at order zero by odd length. For the orthogonal class it is essential to test the image. Already at rank five, the 276 independent marked diagonal polynomials account for only 276 of 686 possible directions in the indicated multiplicity space.

## One plane with an unused neighbour

For the leading orthogonal calculation polarize with four ordinary labels before the specialization to three flavours and two dots. Each letter is an exterior packet of its slots. A singleton is even, a double is odd and a triple is even. The excess is the total number of slots less the letter count. Here it is two. A hook of length $Y$ and excess $e$ is the component $(Y,1^e)$ obtained by applying $e$ simultaneous translations to symmetric singletons. All the following restrictions and multiplication tests on the leading term are natural on the polarized slots. Every subdiagram of the proposed four-row shape fits the physical hook. Consequently its multiplicity maps can be tested after graded specialization and carried back before specialization. One can see this by splitting the polarized tensor powers with the ordinary symmetric-group idempotents. Each retained idempotent has nonzero specialization. No extra physical scalar flavour is assumed.

Write a diagonal monomial as one word on each occupied eigenvalue plane. Sign invariance makes each length even. Take the largest occupied count $p$ of a nonzero term.

* On a plane carrying two letters the word must be a quadratic hook. Restrict the classical cycle to the rank-one simple block on that plane and the commuting spectators. The degree-two invariant in the two colour arguments is unique. Its split is the alternating bracket tensor multiplying the three-letter split relation. The bracket tensor is nonzero. Hence the kernel on the slots is the universal length-two cycle kernel, the quadratic hook. There is no invariant linear primitive.
* For $p<r$ select one occupied and one empty plane and fix the other $p-1$ spectator coefficients. In the two selected planes the positive-degree part is a sum of the same one-plane word on either plane. A term using both would exceed $p$. At the root equating the two planes, restrict to the common jets and the relative rank-one algebra. On diagonal jets write the two lists as $u+v,u-v$, with $u$ common and $v$ relative. The quadratic term in $v$ of $F(u+v)+F(u-v)$ is twice the two-letter polarization of $F$. It must be a quadratic hook for **every** value of the other jets. The rank-one split here acts on the relative letters only.

For clarity, this polarization condition forces the whole one-plane word to be a hook at the three excesses used here. At excess zero it is a symmetric polynomial. At excess one replace the double packet by the exterior product of the two differentials of its singleton variables. The singleton-double condition kills the full alternation of the three labels. This says that the polynomial two-form is closed. At excess two the same test on a singleton and a triple says that the polynomial three-form in the triple coefficient is closed. A closed polynomial form of positive form degree is exact. Contraction with the Euler vector field followed by division by polynomial degree plus form degree gives a primitive. Translating a symmetric polynomial once or twice realizes the corresponding exterior derivative in the double or triple coefficient, respectively. For the triple, apply two translations with the two indices of the primitive two-form. After subtracting this hook only two doubles could remain. The quadratic hook $(2,1,1)$ projects injectively to singleton times triple, since the latter projection is nonzero on a twice-translated quadratic and the hook is irreducible. A pure two-double remainder is therefore zero by the same polarization condition.

At $p<r$ this applies in each occupied position. The top coefficient is a graded symmetric product of $p$ hooks. Ordinary products of the corresponding traces have precisely those separate-plane terms, with an invertible multiplicity for repeated even factors. Subtract them and decrease $p$. Consequently all restrictions with fewer than $r$ occupied planes are marked. The diagonal products of at most $r$ hooks are independent by the same successive leading terms.

## Three occupied planes at a time

At $p=r$ and length $2r+4$ the profiles are exactly
$$
 (6,2^{r-1}),\qquad (4,4,2^{r-2}).
$$
Work modulo products of $r$ separate hooks. Quadratic factors are already hooks by the first test. An unrestricted longer factor could still lie outside the allowed subspace.

Apply the [corrected centralizer restriction](../../centralizer_20261222/RANK.md) to an $SO(7)$ block on any three planes with the remaining planes free. The order-zero map is classical restriction. Since it has a chain lift, the leading image of a surviving class is in the kernel of the first state map. The free variables have zero differential. Taking each spectator coefficient separately gives the same conclusion, including coefficients of odd spectator monomials. Possible incoming first images have [zero Cartan value](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md).

Every relevant three-plane component has length at most ten, excess at most two and at most two boxes below the third row. Its minimum level is at most $2(10+2)+2=26$. In this range the [rank-three calculation](../../so7_sp3_window_20261221/README.md) has no further state maps. All the surviving orthogonal copies here are marked at leading order except $(4,3,3,2)_{10}$. At that exception the [Cartan table](../../so7_sp3_window_20261221/data/cartan.txt) gives six possible directions and six independent marked ones. Thus **every three-plane coefficient must be a marked diagonal value**. Only the length-eight and length-ten tests can survive reduction by separate hooks.

The following calculation imposes this necessary condition on the whole space at once.

1. [character.py](character.py) counts arbitrary plane words and the single-plane hooks, with the ordinary Weyl numerator on the four polarized labels. At a local weight with $n$ nonzero labels the hook multiplicity is $\binom{n-1}{e}$. The unrestricted multiplicities at excesses zero and one are $1,\binom n2$. At excess two include a triple or a pair of distinct double packets satisfying the slot counts. Count graded symmetric products, keeping the number of planes.
2. [planes.py](planes.py) completes each local hook basis by monomials. For each of 154 three-plane weights take all hook products with more than three factors, expand over set partitions onto three planes and quotient by separate hooks. At both primes the rank equals the marked dimension from the rank-three table, expanded by horizontal strips, **minus** the independent products of up to three hooks. This is a rational upper bound on the projected image. Hence these modular bases attain the rational rank and the reductions modulo them are valid over the corresponding local rings.
3. For every candidate on $r$ planes, branch to every choice of three, with the graded permutation sign. Reduce the chosen triple modulo that marked space and keep every spectator coefficient. Stack these equations with all three simple raising equations modulo separate hooks at weight $(2r-2,3,3,2)$. In characteristic zero the joint kernel counts allowed highest vectors in this quotient. Restricting the calculation to this quotient is valid because every separate-hook term satisfies every test and the hook subspace is invariant. The modular rank is a lower bound on the rational rank of the equations. Reversing bases, pivots and column order at the second prime gives the same bounds.

Here “low” counts products of at most $r$ hooks. The last column is the independent marked rank from the [window](../window/PROOF.md#forcing-equality), with the [rank-four table](../../so9_sp4_window_20261221/data/cartan.txt) at four. The raw and low columns count highest copies. The equation matrices act on the full indicated **weight** before imposing the raising equations.

| Rank | Raw diagonal | Low | Columns | Equation rank | Quotient bound | Low + bound | Marked |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 6 | 0 | — | — | 6 | 6 | 6 |
| 4 | 122 | 26 | 6,440 | 6,401 | 39 | 65 | 65 |
| 5 | 686 | 210 | 9,417 | 9,351 | 66 | 276 | 276 |
| 6 | 2,242 | 777 | 10,470 | 10,399 | 71 | 848 | 848 |
| 7 | 5,784 | 2,116 | 10,649 | 10,578 | 71 | 2,187 | 2,187 |
| 8 | 13,134 | 4,979 | 10,661 | 10,590 | 71 | 5,050 | 5,050 |
| 9 | 27,411 | 10,669 | 10,661 | 10,590 | 71 | 10,740 | 10,740 |

## No new direction above rank nine

Use the usual polynomial inner product on graded symmetric tensors induced by a unitary metric on the four labels. Represent the quotient by the orthogonal complement of separate hooks. A monomial in this complement has at least one longer factor outside the hooks. That factor has a transverse slot, since a pure first-scalar word is a hook. At most eight factors have a transverse slot and at most one further longer factor can be pure. Thus for $r\ge10$ every such monomial contains the quadratic word $XX$ in the first scalar $X$.

Remove one whole $XX$ factor by differentiation, then project to the highest type with first row shorter by two. The three-plane conditions are preserved before projection by extracting the $XX$ spectator coefficient. The remaining tests are covariant, hence preserved by projection too. The derivative of this complement remains in the complement. To see injectivity on the highest kernel, write a nonzero highest vector as $x=(XX)y$ in the symmetric algebra on plane words. Raising operators kill $XX$ and multiplication by it is injective, so $y$ is highest of the desired type. Choose the symmetric tensor metric with multiplication adjoint to differentiation in this unit direction. The pairing of the projected derivative with $y$ is then $\langle x,x\rangle>0$. No assumption that $y$ itself satisfies the three-plane tests enters this pairing.

Thus the quotient bound cannot exceed 71. In the space of products with more than $r$ traces the same argument works in both directions. There are at most $r+2$ traces, at most one longer than a quadratic for $r+1$ traces and none for $r+2$. Every such monomial has a pure quadratic. Dividing a highest vector by that factor and multiplying back identify the two high spaces at consecutive ranks. Their multiplicity is 84 from rank nine onward. Exactly thirteen diagonal relations persist by the [window calculation](../window/PLANES.md#rank-induction), giving the matching lower bound $84-13=71$. This proves that the leading Cartan value is marked at every rank.

## Vanishing at every order

Choose the compact highest, right singlet at the lowest level of the copy. The leading orthogonal marked class with the required diagonal value is unique **in that Taylor type after the first pairs are removed**, since its marked kernel consists of the diagonal relations there. Subtract it. The symplectic leading value already vanishes. Now work with homogeneous regular lifts modulo state torsion. A coefficient at order $n$ from the orthogonal starting type has flavour and dotted counts
$$
 (2r-2-n,3-n,3-n;\ 1+n,1+n),\qquad Y=2r+4-n,\qquad 0\le n\le3 .
$$
The symplectic type starts at $n=1$. In particular, powers of the regular parameter cannot arbitrarily mix the other leading marked directions into this homogeneous choice.

For $n=1,2,3$ on the orthogonal side and $n=2,3$ on the symplectic side, the final states at the indicated weights and at all six reverse substitutions of a dot by a flavour are marked at leading order and inject into the Cartan. For $r\ge5$ these weights have transverse cost at most eight and level $4r+14$ or $4r+13$. At excess two their only even length is $2r+2$, covered by the [first identity calculation](../window/PROOF.md#first-identity-length). The other allowed lengths are odd with zero surviving dimension. At ranks three and four [lifts.py](lifts.py) compares the native survivor tables directly with the marked diagonal ranks at all seven weights. At the even length the ranks, including the original weight first, are
$$
\begin{array}{c|rrrrrrr}
3&625&1011&1011&1350&1350&1350&1350\\
4&3355&3977&3977&7185&7185&7185&7185 .
\end{array}
$$

Lift the compact representation equivariantly under compact rotations. Suppose its polynomial restriction vanishes through the preceding order. The reverse currents annihilate the starting bottom. Any earlier nonzero reduction of their action on the lift would have zero Cartan value in an injective lower space. Hence they annihilate it up to this order. At the current order their action has a leading marked value by the same lower-space test. The [equivariance of polynomial restriction](../../so7_sp3_mixed_20261223/README.md#why-these-coefficients-determine-the-products) now says the diagonal coefficient **modulo marked polynomials** is killed by all reverse currents.

The diagonal polynomial space and its marked quotient are direct sums of covariant Taylor modules in each degree. In a lowest right singlet at the specified compact highest weight every row below the third has length two. With $p$ such rows its type and letter number have to be
$$
 (2r-1-p,4-p,4-p,2^p),\qquad Y=2r+5-p,\qquad p=0,1,2 .
$$
The last possibility is the only one below the orthogonal length and has odd length, impossible on the signed diagonal. There is no possibility below the symplectic length. Therefore the coefficient is marked. Subtract its marked lift at that order and iterate. The first difference of two homogeneous lifts with the same fixed quotient vector and zero restriction would give a nonzero vector in one of the injective spaces, also impossible.

Finally the [localization theorem](../../so_sp_product_map_20261221/LOCALIZATION.md) identifies zero restriction with annihilation by a power of the scalar discriminant. Over the ordered scalar triples this confines the primitive to the locus where one triple is zero or two triples coincide up to simultaneous sign. This argument alone does not settle which collision strata actually carry it.
