# Three direct physical correlators

Use the [complete physical states](BLOCKS.md) and the [two integrated insertions](../physical_probes_20261220/PHYSICAL.md#integrated-local-insertions) of the earlier test. Keep their current coefficients, the homogeneous vacuum subtraction, unit cylinder, gauge covariantization and mixing prescription. For the third probe use the energy insertion with an additional right rotation on each of its two fields, summing the three right axes. The Killing derivative includes the spin action. On a spin $J_R$ mode the paired derivatives on dual modes give the positive sum $J_R(J_R+1)$. Equivalently the three generators have the same trace of their squares, and three times the mean squared magnetic weight is that Casimir. These are physical insertion choices made independently of the external state.

Every weak Wick matching uses the complete radial two-point contraction with one line marked in turn. For $2J_L=1$ exactly one letter has two slots. The other letters have zero left weight. On the two-slot letter with $n$ dots the energy is $(3+n)/2$, the sum of internal charges is $(1+n)/2$, the left weight is $1/2$ and the right spin is $n/2$. The physical marks are

| $n$ | Energy | Internal | Additional right rotation |
|---|---:|---:|---:|
| 0 | $3/8$ | $1/32$ | 0 |
| 1 | $1/2$ | $1/16$ | $3/8$ |
| 2 | $5/8$ | $3/32$ | $5/4$ |

This proves all three spectral windows by positivity. In arbitrary physical columns, expand their Wick pairing into three forms $G_0,G_1,G_2$ by the row of the table. Each form is positive semidefinite since disjoint Taylor species are orthogonal. **Every entry** is specified by using each row's coefficient on the corresponding Wick contraction, also between the stable columns and the extra column. In particular if $G$ is their sum and $P_E,P_R$ are the two original forms,
$$
 P_E=4P_R+\tfrac14G .
$$
All cross-length entries vanish in the limit by the free contraction rule. This resolves a genuine extra linear relation of the two probes on this spin sector. It does not hold at general spin. No independence assumption is made on these matrices.

In a normalized state put $x=\langle n\rangle$, $y=\Pr(n=2)$ with weights given by the three forms. The three mean marks are
$$
 \tfrac38+\tfrac{x}{8},\qquad
 \tfrac1{32}+\tfrac{x}{32},\qquad
 \tfrac{3x}{8}+\tfrac y2.
$$
More generally transporting all three forms by an arbitrary real or complex basis change gives the same quadratic identities. Their derivation uses the full correlators, independently of any claim that an insertion preserves harmonic representatives.

## The rectangular ensemble

Here $s=0$. In the transposed Taylor calculation the special two-slot letter is an exterior pair. This can be seen before specialization with $d$ distinct ordinary slot labels. With the graded permutations restored, the image of the wedge is the antisymmetric part of the tensor square. Its embedding is isometric up to a constant common to the pair: two different labels have two signed arrangements whereas the identical odd label has one. In divided coefficient coordinates the identical pair has half the Wick weight of a distinct one. Equivalently, replacing the scalar of a mixed plus-scalar letter by a plus dot gives twice the divided double dot, with norm ratio $1/2$. This is precisely the induced two-slot metric. The remaining slots are singles. Permutation of equal letters and contraction of all colours give the metric in the multiplicity space.

Consider first the rectangle $t=(p,p,p)$ on labelled slots. Restrict the Specht space to permutations of the first $d-2$ slots and the last pair, taking the alternating line on the pair. There is only one possible remaining shape, $(p,p-1,p-1)$, once. The last pair can be taken to be the marked pair of the letter. Thus every realization of the rectangle uses the same slot embedding, with arbitrary colour multiplicity and invariant form. More explicitly, specifying the pair gives a module induced from the stabilizer of a pair. In the alternating component only that one spectator shape can couple to $t$. The restriction of a vector to a specified pair is the unique intertwiner onto that component up to the colour column. The sum over all choices of pair gives its norm up to the same constant. It follows that the weights for counting dots in the marked pair can be calculated entirely on $t$ with each unordered pair weighted by its alternating part $(1-(ij))/2$, where $(ij)$ exchanges those two slot positions. This is the slot calculation of the physical Wick form, without an assumption on the colour state or on the action outside $t$.

Choose $k$ fixed labels for the dots in the polarization. They carry the sign representation, since the physical plus slot is odd in the transposed convention. The other labels are in shape $\nu$. The sum of transpositions on $t$ is the sum of its box contents (column minus row), $3p(p-3)/2$. Thus the sum of all alternating pair weights on any unit vector is
$$
 \frac12\left(\binom{3p}{2}-\frac{3p(p-3)}2\right)
 =\frac{3p(p+1)}2.
$$
For a fixed slot the sum of the transpositions incident to it has eigenvalue $p-3$, the content of the unique removable box. This follows also by subtracting the transposition sum of the remaining shape. The incident alternating weight is $(3p-1-(p-3))/2=p+1$. Dot-dot pairs have weight one. Hence
$$
 x=\frac{k(p+1)}{3p(p+1)/2}=\frac{2k}{3p},\qquad
 y=\frac{\binom{k}2}{3p(p+1)/2}=\frac{k(k-1)}{3p(p+1)} .
$$
These are quadratic-form identities for every normalized vector of this type, including arbitrary coherent mixtures of the extra and stable directions. Polarization gives the corresponding bilinear identity on this subspace. Off-subspace entries are still present in the full forms.

[review.py](review.py) uses a second calculation. On $\nu$ count the tableaux for the last two scalar slots to be alternating by removing every vertical pair and summing the remaining tableau counts. For a mixed pair take the last scalar and first dot. The $k$ dots occupy the final vertical strip, with first dot in row $4-k$. For each possible last scalar corner use the diagonal adjacent-exchange coefficient, the reciprocal of the content of the first dot minus that of the last scalar. Weight these by the tableau numbers after removing that scalar. Multiply the three mean alternating weights by the respective numbers of scalar, mixed and dot pairs, then divide by their sum. The commuting spectator permutations make the traces of these averages sufficient. This gives the three probabilities independently, using the hook-length formula. For instance at $p=13,k=2$ they are $82/91,2/21,1/273$.

## The translated ensemble

Append a plus dot to each of $Y$ first jets in turn. Exactly $k-1$ positions already have a dot. The coefficient for the other $Y-k+1$ positions is one and the new Wick weight is one. For each old dot the coefficient is two with new weight $1/2$. The differentiated letter in a ket must contract with the differentiated letter in the bra. Grouping by the original Wick matching accounts for all repeated species: each matched position is marked once, including its two divided factors. Thus for every parent vector the total relative weight is $Y+k-1$, with the two-dot contribution $2(k-1)$. We obtain
$$
 x=1+\frac{2(k-1)}{3p+k-2},\qquad
 y=\frac{2(k-1)}{3p+k-2}.
$$
As a physical control, use the translation of the protected $\operatorname{Tr}(\lambda_+\phi^1)$ in the stress-tensor multiplet. The two derivative placements have norms $2\dim\mathfrak g$ and $\dim\mathfrak g$ with zero mutual pairing. The three exact normalized values are $7/12,1/12,23/24$.

## An extra mark

At $k=1$ the third probe in window units is three fifths of the first throughout this length. At $k=2,3$ it is **not affine** in the first even after restriction to the harmonic multiplicity. To check this, use an additional external state from a flavour translation. Remove a box of $\nu$ in row $i=1$ for $k=2$, or $i=3$ for $k=3$. The terminal parent with that flavour and $k$ dots exists by [the last selection column](selection.txt). Couple the translation to the branch returning to $\nu$. The parent and one added flavour have their product metric before translation. The full squared norm of the image relative to this metric is $Y-\nu_i+i$ by the translation anticommutator and content of the added box. In the part with one dot on the pair there are exactly $k$ choices of old dot and no old flavour exchange. The distinct new label is always a flavour. The same Wick counting therefore gives the identity times $k$ on this product space. There are no two-dot terms. Hence
$$
 x=\frac{k}{Y-\nu_i+i},\qquad y=0 .
$$
The three points in $(x,y)$ have nonzero signed area, by [the exact minors](data.json). In fact after subtracting this third point the two-row determinant, in rectangle then translation order, is
$$
 \begin{cases}
 \displaystyle \frac{2}{9p^2}-\left(1-\frac1{3p}\right)\frac{2}{3p(p+1)}
     & k=2,\\[6pt]
 \displaystyle \left(\frac2p-\frac3{2p+3}\right)\frac4{3p+1}
   -\left(1+\frac4{3p+1}-\frac3{2p+3}\right)\frac2{p(p+1)}
     & k=3 .
 \end{cases}
$$
These reduce to $4(1-p)/(9p^2(p+1))$ and $-8(p-1)/[(p+1)(3p+1)(2p+3)]$ respectively after collecting the factors. The two original probes remain affinely related. This check supplies a different response in the same physical symmetry block.
