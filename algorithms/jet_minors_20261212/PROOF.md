# Native coordinates, exact rank certificates and decoding

All ranks and vectors claimed here are over the rationals. A determinant residue different from zero proves a lower bound, including for rational entries when every denominator in the construction is a unit at the chosen prime. Upper bounds below use characters, identities, differentials and Cartan restriction. A zero residue alone never supplies an upper bound. The unexpanded quotients of determinants are exact rational coefficients.

## Letters, signs and spin

The three numbers in a letter are the two nonnegative dotted degrees $a,b$ and the first theta bit $t$. Both other theta degrees vanish throughout the requested sectors. The flavour raising constraints hold identically. The letter has parity $1-t$, code $16a+2b+t$ and is absent at $(0,0,0)$. A hexadecimal word is a sequence of bytes in written order. Bit 7 ends a trace. There are no traces of length one. The trace of a graded cyclic rotation has the sign from crossing its odd letters. Products of traces have the graded permutation sign. A reversal of a length $l$ trace with $f$ odd letters carries $(-1)^{l+f(f-1)/2}$. For Sp3 impose reversal on each trace. For SU3 use the simultaneous reversal $P$ of all traces and the projector $(1+\epsilon P)/2$ in charge conjugation $\epsilon$. All signs, including stabilizers that kill a word, are applied before retaining the least byte string. The same rule gives canonical coordinates of arbitrary words.

In the native Taylor convention a letter is split by
$$
 QX_{a,b,t}=\sum_{\substack{u+v=(a,b,t)\\u,v\ne0}}(-1)^{u_t}X_u X_v.
$$
Use the odd Leibniz rule. The sign in algebra.hpp is written as $(-1)^{t+(1-u_t)v_t}$, equal to the displayed sign since $u_t v_t=0$. A triple split into $u,v,w$ has signs $(-1)^{v_t}$ and $(-1)^{1+v_t}$ from the two parenthesizations, so $Q^2=0$. This derivation intertwines the spin operations, conjugation and finite specialization. Each term is either a commutator or a graded commutator after pairing the two orders. It therefore restricts to zero on a Cartan subalgebra.

The dotted raising and lowering operators act respectively by $(a+1)X_{a+1,b-1,t}$ and $(b+1)X_{a-1,b+1,t}$, omitting negative degrees. The two weight spaces in each sector have $a-b=h\ge0$ and $h+2$. In each finite-dimensional irreducible the latter weight lowers injectively, and its image misses exactly the highest vectors of weight $h$. The quotient by this image therefore represents the required highest weight. With $L$ the lowering matrix, let $J$ be the recorded pivot rows and $K$ the complement. Write $E_R$ for column injection at an ordered index list $R$, and superscript $T$ for transposition. The raw-to-stable coordinate map is
$$
 S=E_K^T\left(1-L(E_J^TL)^{-1}E_J^T\right).
$$
The list of upper words fixes column order. Equivalently, the literal highest lift of a raw representative at weight $h$ is
$$
 \Pi_h=\sum_{k=0}^{b}\frac{(-1)^k F^k E^k}{k!(h+2)(h+3)\cdots(h+k+1)},
$$
where here $b$ is the total minus degree and $E,F$ are raising and lowering. The empty denominator is one. The identity $E F^k E^k=F^k E^{k+1}+k(h+k+1)F^{k-1}E^k$ on weight $h$ proves the claim by cancellation. The lift commutes with the differential, so applying $Q$ before projection gives the exact projected action.

## Finite dimensions independently of all pivot searches

For fixed letter content use the product of symmetric groups permuting equal letters. Average the colour character against the trivial character on even slots and the sign on odd slots. For a species with multiplicities $m_i$ of cycles of size $i$, the averaging weight is $1/\prod_i i^{m_i}m_i!$, multiplied in the odd case by $\prod_i(-1)^{(i-1)m_i}$. dimensions.hpp uses integral class sizes, then exact division. Subtract the upper dotted weight count from the lower count. This applies independently within each multiset of $(a+b,t)$. Symmetric group characters in the implementation use the alternant recurrence. Subtract the chosen cycle length from one shifted row length $\lambda_i+6-i$, reorder decreasingly with permutation sign, discard duplicates and negative shifted entries, and recurse.

For SU3 first keep all matrix slots. By Schur–Weyl decomposition the invariant endomorphisms of the tensor power are the direct sum of the matrix algebras on Specht modules of shapes with at most three rows. Permuting slots by $\sigma$ has trace $\sum_\lambda\chi_\lambda(\sigma)^2$ there. In orthogonal real Specht bases transposing the matrix slots acts by transposition of these endomorphisms, so the twisted trace is $\sum_\lambda\chi_\lambda(\sigma^2)$. Passing to traceless slots is inclusion-exclusion over cycles, with sign minus per removed cycle. The global minus transpose contributes $(-1)^n$ on $n$ original slots to the twisted trace. Average ordinary and signed twisted traces with weights $1/2$ and $\epsilon/2$.

For Sp3 one adjoint slot is the symmetric square of the six-dimensional defining representation. In the tensor power of twice as many defining slots the symplectic invariant theorem gives one Specht summand each for shapes with paired rows and at most six rows. Equivalently these are exactly the shapes with even column lengths. The projector symmetrizing each pair averages the two lifts of each slot cycle of length $l$, with cycle types $(l,l)$ and $(2l)$. The two occur equally often, according to the parity of the internal swaps around the cycle. This gives the average in colour(). In both cases invariant contractions span the trace words. The independent counts therefore bound the finite images, and each saturated pivot search proves completeness.

## Relations and maps

For Sp3 a path matrix $A_i$ of length $l_i$ with $f_i$ odd letters has symplectic adjoint $A_i^\#=(-1)^{l_i+f_i(f_i-1)/2}\operatorname{rev}(A_i)$. The self-adjoint combinations $B_i=A_i+A_i^\#$ satisfy
$$
 \frac{\operatorname{Pf}(J(1+\sum z_iB_i))}{\operatorname{Pf}(J)}
 =\exp\!\left(\tfrac12\operatorname{tr}\log(1+\sum z_iB_i)\right),
$$
where $J$ is the symplectic form here and each formal parameter $z_i$ has the parity of the path. The polynomial on the left has degree at most three. Its four-distinct-parameter coefficient vanishes. For a permutation of the four paths the right side gives one trace per cycle, the graded permutation sign, and $(-1/2)^{\#\text{cycles}}$. Reversing a whole cycle with all path orientations exchanged pairs two identical signed terms. Fix its first path orientation, removing one factor $1/2$ per cycle. This gives precisely the 105 terms in emit(). Empty or one-letter paths are unnecessary. For the smaller SU3 factors the degree-four coefficient of $\det(1+\sum z_i A_i)$ similarly gives the ordinary 24-term polarized trace identity without path flips.

The packet stores each selected identity as a spectator and four paths, slash separated. Apply the spin quotient to the identity expansions. In the formula for $S$ replace $L$ by this identity matrix, $J$ by its recorded row pivots and $K$ by the finite subset. The resulting map $R$ sends stable coordinates to finite coordinates. Character saturation proves these are all relations.

For the main SU3 sectors a faster dual construction is used. Put the diagonal form $D$ on raw words with weight
$$
 D_{ww}=\left(\prod_{\text{letters}}\binom{a+b}{a}\right)
 \frac{\prod_{\text{traces}}\#\operatorname{Stab}_{\rm cyclic}
 \ \prod_{\text{identical traces}}(\text{multiplicity})!}
 {\#\operatorname{Orbit}_{P}(w)} .
$$
This follows from the tensor-product norm by signed cyclic and graded symmetric averaging. The omitted common factors depend only on trace lengths and commute with the spin action. Conjugation averaging divides the norm by the orbit length. The binomial ratio $(b)/(a+1)$ makes raising and lowering adjoint. Thus the unique orthogonal highest lift is $D^{-1}S^T(SD^{-1}S^T)^{-1}$. The small Gram blocks are inverted with explicit nonzero pivots.

Each recorded sample supplies a literal linear functional on finite matrices. For its sorted letter content, assign each odd occurrence its own ordered Grassmann generator and a matrix $u v^T$ with $v=u\times r$. Sum over its repeated-species assignments with the alternating sign. Bosonic occurrences of the same letter share a traceless matrix. Take the coefficient of the complete ordered Grassmann monomial at the specified bosonic multidegree, assigning zero to other contents. Evaluate the original minus its simultaneous negative transpose. This is twice evaluation on the odd projector. Random integers are generated from the recorded 64-bit seed by the three successive unsigned xor shifts left 13, right 7, left 17, followed by remainder modulo 251. The generator consumes three coordinates of $u$ and three of $r$ for each odd occurrence in sorted order, then three row-major $3$ by $3$ bosonic matrices, replacing the last diagonal entry by minus the sum of the first two. The integer lift uses the exact cross product and diagonal replacement. Each reduction modulo 251 is thus the reduction of an ordinary rational linear functional. The method only needs independence of the selected samples. It assumes no probability of correctness.

Compose these evaluations with the orthogonal highest lift, obtaining $M$ on stable coordinates. The finite subset $K'$ gives a square matrix $M E_{K'}$ with nonzero recorded pivot reductions. The exact reduction and every finite identity are
$$
 R=(M E_{K'})^{-1}M,\qquad e_j-E_{K'} R e_j\quad (j\notin K').
$$
Use $RS$ for the full raw map. Finite basis words are the stable subset indexed by $K'$. In all groups the packet lists native split summands for each finite source basis word. Sum signed destination columns of $RS$ for the finite differential. On the main SU3 differential tests we retain the invertible left factor $M E_{K'}$ and use $M S$ directly. Its rank and its kernel are unchanged. This specifies the exact maps without flattening large rational inverses into decimal strings.

## Cartan detection

Restrict the matrices to diagonal Cartan coordinates before taking the dotted-spin quotient. For SU3 the three entries are $x,y,-x-y$. A length-$l$ trace contributes $(-1)^l$ for each binary assignment and one extra unit for a monochromatic assignment. For Sp3 the six entries are $x,y,z,-x,-y,-z$. Odd traces vanish and even traces give twice the sum of monochromatic assignments. Sort monomials by letter code with the Koszul sign, killing odd repeats. The diagonal monomial bytes have colour offsets 128 for SU3 and 64 for Sp3, in ascending order. For the latter diagonal test the total Taylor degree exceeds the length by one, so no letter needs degree above two.

At weight zero take every monomial appearing in the selected columns, including the SU3 product columns. Repeatedly add every weight-two monomial that could lower to a retained monomial, and every nonzero term in its lowering. This reaches a finite closed set. No other lowering column can enter the set. The full-column-rank test on the retained parents makes the identical quotient formula for $S$ exact on this set. Extend its coordinate functionals by zero outside. The listed restrict rows in this quotient define a map called $C$ below. Their number is selected by a modular search. Only the subsequent nonzero minors involving those rows are used. In particular this search does not assert that they span every diagonal functional over the rationals.

All such Cartan functionals kill boundaries. The graviton representatives used in [the product construction](CARTAN.md) lift to traces of graded symmetrized first-degree letters. Their bare letters are closed because they do not split. Ordinary and exterior Taylor differentiation preserve trace closure. Indeed differentiating the full generating-series square gives the graded product rule. Removing the undifferentiated ghost deletes exactly the two endpoint terms, which on differentiation give an inner graded commutator with the first derivative of that ghost. Its trace vanishes. This proves closure of the differentiated trace representatives and their products.

## Rank and quotient proofs

The dimensions from the development check are provided here as a readable decoding example. The solver regenerates them from the charges.

| Group | Length | Raw | Stable highest | Finite highest |
|---|---:|---:|---:|---:|
| Sp3 | 8 | 12805 | 2624 | 2559 |
| Sp3 | 9 | 12626 | 2870 | 2689 |
| Sp3 | 10 | 6195 | 1455 | 1281 |
| Sp3 | 11 | 1182 | 228 | 186 |
| SU3 | 5 | 5115 | 537 | 388 |
| SU3 | 6 | 16270 | 2091 | 1169 |
| SU3 | 7 | 33400 | 4991 | 1896 |
| SU3 | 8 | 41509 | 6609 | 1588 |
| SU3 | 9 | 29910 | 5038 | 694 |

For Sp3 the stable rank witnesses at lengths eight and nine sum to $1672+1198=2870$. Since the maps compose to zero this proves both ranks, and the specialization of all stable cohomology at length nine is zero. The rank on length-eight identities is at least 65 by restrict8. This part of the image vanishes after finite reduction. The finite rank is thus bounded by $1672-65=1607$ and finite8 reaches the bound. At length ten the stacked outgoing and Cartan map has rank at least 200 by joint10. Both components kill incoming boundaries, so the length-nine outgoing rank is at most $1281-200=1081$. The minor finite9 reaches that bound. The complete finite quotient and fortuity quotient both have dimension $2689-1607-1081=1$.

For SU3 the successive lower bounds on differential ranks from lengths five through eight are $344,825,1037,551$. The equalities $344+825=1169$ and $1037+551=1588$ prove all four ranks by nilpotence. In the joint7 minor the coordinates of the differential precede those of $C$. The selected columns with differential pivots already give the rank-1037 minor of the differential. The remaining cohomology dimension is $1896-825-1037=34$.

Every proper product at length seven has a bipartition $2+5$ or $3+4$. The factor dotted spins must match, and the conjugation signs must be opposite. For first factor length $n$, first theta count $f$, total dotted degree $d$, and twice-spin $s$, the two highest dotted pairs are $((d+s)/2,(d-s)/2)$ and $((8-d+s)/2,(8-d-s)/2)$. Thus $0\le f\le3$, $0\le d\le8$, $s=d\bmod 2,d\bmod 2+2,\ldots,\min(d,8-d)$ cover all cases for each sign. This yields 240 assignments. Compute the finite highest dimensions of both sides and discard empty chain pairs. For each surviving factor subtract the incoming and outgoing modular rank lower bounds from its characteristic-zero chain dimension. This is an upper bound on its cohomology. The rational Cartan rank of all products of differentiated degree-two and degree-three traces at weight $s$ minus that at weight $s+2$ is a lower bound in conjugation $(-1)^n$. Use zero in the other conjugation. Of 86 nonempty chain pairs, 26 have both upper bounds positive. In every such pair both sides saturate the respective Cartan lower bound. All other pairs have a vanishing factor. The 26 productive pairs therefore have cohomology generated by these trace products.

At length seven these generators have degrees $2,2,3$. Consequently the Cartan image of all proper classes has dimension at most $176-143=33$ by complete rational weight-space elimination. The integral product columns $B$ in the packet are independent after applying $C$ by the initial pivots of joint7. Each is the image of a proper cycle. The stacked map $(Q_7,C)$, even with those image columns adjoined, must have rank at most $1896-825=1071$ since each adjoined column is already the image of a cycle. The joint7 minor attains 1071. Therefore $C$ is injective on cohomology, the proper dimension equals 33 and the primitive dimension equals $34-33=1$.

## Explicit cycle and detector

Use finite source coordinates for each group. Let $A$ be the outgoing matrix (SU3 uses the invertible evaluation coordinates), $U$ its recorded independent rows, $I$ its independent columns and $x$ the index on the cycles line. For Sp3 use finite9. For SU3 use D_rows and D_columns. The exact cycle is
$$
 g=e_x-\sum_{i\in I} e_i
 \frac{\det(A_{U,I}\text{ with column }i\text{ replaced by }A_{U,x})}
      {\det A_{U,I}} .
$$
Here column $i$ means its position in the specified ordered subset. This lies in the full kernel since the displayed rows witness the full rank. To obtain literal trace expressions replace each $e_j$ by the finite basis word with its conjugation projector, followed by $\Pi_0$. All indices, signs, numerator determinants and denominator determinants are specified by the packet. Coefficient one on $x$ fixes the representative, with no change of Taylor convention.

For Sp3 write $T$ for the incoming columns selected by finite8. The square matrix $[T,E_I,e_x]$ has nonzero determinant by detector9. The determinant with its last column replaced by any test vector, divided by the original determinant, is a detector. It kills the full incoming image and evaluates to one on $g$. The stable specialization contributes no additional directions.

For SU3 take the detector_components rows of $C$ and of the product matrix $B$, denoting these restrictions by $C_*$ and $B_*$. Eliminating the outgoing pivot block of joint7 leaves $[B_*,C_*g]$ up to column order. Its determinant is nonzero. On a test vector $v$ the exact detector is
$$
 \frac{\det[B_*,C_*v]}{\det[B_*,C_*g]}.
$$
It kills boundaries and all proper products and evaluates to one on the cycle.

The in-process independent check recovers decisive split columns by scanning right subletters, using the simplified sign, and finding the full cyclic or dihedral orbit with explicit inversion counts. It recomputes ordered determinants on transposed matrices with a separate elimination and checks the annihilation of lowering on the Cartan coordinates. Sp3 checks both finite differential minors and the complete detector matrix. SU3 additionally checks raising on every integral product polynomial and reconstructs the Cartan test on the decisive source words by direct binary assignment, then compares the transposed joint determinant. These checks reuse the certified basis and coordinate maps. They are independent evaluations of the decisive minors, not external authorship or a second implementation of every preparatory step.

## Packet grammar and arithmetic

Line fields are whitespace separated. Index lists and word lists start with their length, all indices are zero based, and each sector header gives length, plus, minus, theta, conjugation (zero for Sp3), raw, stable and finite counts. The word and upper lists specify the two weight bases. Stable and finite lists are nested indices. Each identity gives its stable pivot, then the path data. SU3 samples give content, seed and the global stable-column pivot. A Q block gives source and destination lengths and source count. A split line gives its finite source index followed by raw destination index and signed multiplicity pairs, including repeated contributions. A factor line gives $n,f,a,b,\epsilon$ of the first factor, both dimensions, then the two lower-upper pairs when both dimensions are positive. Product lines list the number of terms and pairs of low-byte-first integer monomial keys and signed coefficients. Diagonal basis and pivot lists use the same quotient conventions. Each minor records its determinant modulo the header prime and the following two ordered lists give rows and columns. For joint7 negative column $-1-j$ is product $j$. For detector9 unit columns are offset by the dimension at length eight. Checksums can be reproduced independently from the exact text.

For SU3 one entry in an unreduced sample or differential evaluation has fewer than 20000 contributions of magnitude at most $250^2$. A further fewer than 10000 elimination updates of the same bound still fit signed 32-bit arithmetic. Each alternating sum is bounded by $6!\cdot250^6<2^{58}$ before reduction and multiplication by a pure trace. The transposed minor reduces every entry before the check. Sp3 uses signed 64-bit delayed updates, at most one per pivot coordinate per elimination step, with fewer than 13000 columns and prime 65521. Spin actions and identity expansions have only the recorded bounded word lengths and at most 105 terms per path tuple. Character and exact product arithmetic use widened signed integers for accumulations and checked division. No floating-point tolerance participates in acceptance.
