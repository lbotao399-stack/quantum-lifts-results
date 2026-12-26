# Codimension-one fixed loci on the Uhlenbeck space

[Mass derivative](GEOMETRY.md) · [Deformation character](TANGENT.md)

Take the framing torus times the two plane rotations as in [(24)](GEOMETRY.md). For a connected subtorus $H$ of codimension one there are two possibilities.

* If $H$ contains the framing torus, it fixes only configurations of points. Nonzero positions require that one of the coordinate characters $E,F$ vanish on $H$.
* Otherwise the rotations remain independent on $H$. Besides the point $o$ there can be just **one orbit**. It exists exactly when, for a signed root $\alpha$ and positive integers $p,q$,
$$
 \alpha\cdot u+pE+qF=0\quad\text{on }H,\qquad n_\alpha pq\le k .
\tag{29}
$$
Its smooth bundle has charge $n_\alpha pq$ and the remaining point charge is at the origin. The coordinate on the punctured orbit transforms with the displayed character, including any common integer factor.

Here all loci can be taken reduced. The localizations use cycles.

## Framing invariance

For a framing subtorus the smooth bundle reduces to its centralizer. We recall the proof of [Braverman–Finkelberg–Nakajima, §4.2](https://arxiv.org/abs/1406.2381) to keep track of the dependence on length. Each change of framing in the subtorus extends uniquely to a bundle automorphism. Indeed an automorphism trivial on the framed line is trivial, by using a faithful vector bundle and the successive negative twists along that line. Uniqueness gives a torus action on the bundle. The fibre homomorphisms are conjugate to that on the framed line, since their conjugacy type is locally constant. Frames identifying these homomorphisms give the centralizer reduction. In the reverse direction the reduced framing action extends tautologically. The quotient of a Levi by its derived group is a torus. Every framed torus bundle is trivial with its trivialization fixed by the framing, since restriction to the line is an isomorphism on the Picard group.

For the full framing torus there is only the trivial bundle. This proves the first assertion, including uniqueness of the full fixed point. In the second case take the identity component of the intersection of $H$ with the framing torus. Its codimension in the latter is one. Either its centralizer is the torus again or the vanishing roots are precisely a pair $\pm\alpha$. In the latter case the derived Levi is the root $SL(2)$ since $G$ is simply connected. The reduction above is canonical for framed objects. In particular no further normalizer quotient is taken. The framing torus acts on the reduced problem through its action on this root group, which can be written with two framing weights whose difference is $\alpha\cdot u$.

The basic instanton charge is multiplied under this inclusion by
$$
 \frac{|\alpha^\vee|^2}{|\theta^\vee|^2}
 =\frac{|\theta|^2}{|\alpha|^2}=n_\alpha
$$
for any long root $\theta$. Indeed restriction of the invariant quadratic form to the diagonal coroot of the root group computes the embedding index. The long-root embedding has unit index. This is the ratio in [§2.1, (2.1.1)](https://arxiv.org/abs/1406.2381) expressed in the [root lengths used here](ZERO.md). The simply laced specialization of that reference is unnecessary for the centralizer argument and this ratio.

## Stable and costable data

Use the Atiyah–Drinfeld–Hitchin–Manin description with internal space $V$, two-dimensional framing $W$, matrices $B_1,B_2$ on $V$, and maps $I:W\to V$, $J:V\to W$. The equation and torus action are
$$
 [B_1,B_2]+IJ=0,\qquad
 (B_1,B_2,I,J)\longmapsto
 (t_1 B_1,t_2 B_2,Ig^{-1},t_1t_2gJ).
$$
Here $t_1,t_2$ have characters $E,F$ in additive notation and $g$ is the framing matrix. See [Nakajima–Yoshioka, §3, proof of Theorem 3.7](https://arxiv.org/abs/math/0311058). Work modulo change of basis in $V$. Stability means the words in the matrices on the image of $I$ span $V$. Costability means the common kernel of $J$ applied after all words is zero. Both conditions hold on the smooth bundle locus.

If $V\ne0$, at least one matrix entry of $J$ applied to a word on $I$ is nonzero. If the input weight is $x$ and the output weight is $x'$, the value transforms with character
$$
 x'-x+pE+qF
$$
where the word has $p-1$ occurrences of $B_1$ and $q-1$ of $B_2$. This character vanishes on $H$. Independence of the rotations precludes equal input and output. It also forces the same ordered colours and the same two counts for every nonzero entry. Choose the sign of the root so that $x'-x=v=\alpha\cdot u$.

The unused input vanishes by costability, and the unused output by stability. Hence $IJ=0$ and the $B_i$ commute. All monomials on the one input with exponents $0\le i<p$, $0\le j<q$ are nonzero, because multiplication by their complementary monomials reaches the nonzero output. They are independent by applying each such complementary monomial followed by $J$. Any other monomial is killed by $J$ after all words and is zero by costability. Thus $\dim V=pq$. Conversely, multiplication by the two variables on the quotient by their powers $p,q$, with $I$ inserting the unit and $J$ extracting the top coefficient times any nonzero scalar, gives exactly these stable and costable data. They are fixed by $H$ since the monomial basis absorbs the action and the top scalar is invariant there.

In this basis the only free coordinate is the nonzero top scalar. Its value is a matrix entry of $JB_1^{p-1}B_2^{q-1}I$ and transforms with the full character in (29). The matrix description and the inverse construction are algebraic on the punctured orbit. The bundle reduction preserves this orbit and its stabilizer. Equivalently the embedding for the root subgroup is closed by [Braverman–Finkelberg–Gaitsgory, Lemma 6.2](https://arxiv.org/abs/math/0301176). Adding point charge uses the product description of the stratum. The only positions fixed by the two independent rotations are at zero.

## The orbit cycle

The ambient affine space of the moduli problem can be chosen to have positive weights under simultaneous positive dilation of the plane, except for constant coordinates. For instance embed by a faithful representation into the ordinary affine instanton space by the same Lemma 6.2. Its coordinates are generated by nonempty word traces and the framed word entries above. These all contract under dilation. Thus the orbit closure contains $o$. In the orbit coordinate its coordinate ring is generated by nonnegative powers, with greatest common divisor one for the positive exponents since the coordinate parametrizes the orbit without a finite quotient. Its normalization is the affine line with the stated weight. This proves the factor $1/(v+pE+qF)$ for the orbit cycle in [the residue argument](GEOMETRY.md#residues-without-smoothness-of-the-compactification).
