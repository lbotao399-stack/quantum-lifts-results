# Dimensions and restriction to the identity ideal

[Window](README.md) · [Endpoint resolution](RESOLUTION.md) · [Rank script](run.py) · [Checks](receipt.txt)

Let $I$ be the specialization kernel in the stable trace complex $C$ at $Sp(3)$. Take the sign twist and the two parts $F_4,G$ of the endpoint resolution. At a fixed transposed Taylor diagram $t$ of degree $d$ use the [suspended join and open bar contraction](../so11_window_20261220/RESOLUTION.md#joining-letters). A join uses an ordinary edge. It anticommutes with each odd opening since the selected edges must differ, including when they meet a letter. The same calculation works on the four-edge map $T$ with its one odd substitution. Thus taking the endpoint differential first computes the dual of $I$.

## Taking the joins first

After joining, every open path of size $k$ is a symmetric row of singles. Its two endpoint labels of parities $i,j$ exchange with sign $(-1)^{k+ij}$ since the letter ends are alternating. A closed factor of even length $k$ and excess $q$ gives the hook $(k,1^q)$ with parity $q$ before native evaluation. A marked edge opens a circle, so filter by total excess on the closed factors. Pure open corrections remain open. On the associated graded one tensors by all positive hooks and uses only open paths and closed scalar rows in the differential. Indeed, in the quotient by smaller closed excess no operation can cut a positive hook. On the rest symmetric open words and scalar circles are a subcomplex inducing the join homology. This inclusion is a quasi-isomorphism by filtration in resolution degree.

For $F_4^p$ and $G^p$ the numbers of open paths are $4+p,9+p$ and the original lengths are $d-p-q,d-p-q-2$. [dimensions.py](dimensions.py) computes their multiplicities from the endpoint shapes. A cycle of $l$ equal paths has two endpoint lifts, $(l,l)$ and $(2l)$, with sign $(-1)^k$ on the latter. Take their average and the symmetric row of $k$ slots at the $l$th powers. Multiply by the closed factors and take the Schur coefficient. Separately start at the $C_3$ Weyl vector $(3,2,1)$, add $l$ times any of the 18 roots or the zero weight with multiplicity three, discard walls and fold with the permutation and reflection signs. At every cycle type the invariant multiplicity equals the stable matchings minus the lost endpoint diagrams. The 170,553 relation cochains before joining and 5,783 coordinates after joining have equal alternating sums at every $t$.

For one pair of ends let $A,B,C$ in [scalar.py](scalar.py) stand for $xx,x\beta,\beta\beta$ and $L$ for an unmarked scalar trace. The $A$ occur in even size and $C$ in odd size. Suppress the argument of their generating series on equal singles. The cuts are
$$
\begin{aligned}
\delta A&=2A B_{\rm even},&
\delta C&=-2B_{\rm even} C,&
\delta B_{\rm odd}&=AC,&
\delta B_{\rm even}&=0,&
\delta L_k&=2kB_k .
\end{aligned}
$$
These follow by inserting $x\beta+\beta x$ at every internal edge. For the two pairs in [local.py](local.py) insert $x\beta+\beta x-y\alpha-\alpha y$. Pass the cut through the initial endpoint with its parity sign. The three symmetric endpoint coordinates use spin one and the alternating coordinate spin zero. As in the [orthogonal spin calculation](../so11_window_20261220/OPERATIONS.md#projection-and-removal-of-a-boundary), multiplication is exchange and projection of horizontal strips with odd signs and the ordinary coupling of the auxiliary spins.

[source.cpp](source.cpp) works in the kernel of all reverse shifts projected along the forward images. The integer dimensions are checked against the preceding character and the sections inverted in the working field. The reverse shift kernel has the required dimension over the rationals and each modular projection checks both complementary ranks. The cut matrices square to zero. For each matrix elimination stores cycles and functionals with identity pairing, including the full incoming rank. The second calculation at 239 reorders the endpoint generators and also computes each full transpose rank.

[inter.cpp](inter.cpp) evaluates $T$ of the [endpoint proof](RESOLUTION.md#the-map-between-them) on these sections. Replace exactly one $\beta$ by $y$, open four additional edges with $yy^{\mathsf T}$ and retain total spin zero. On a closed circle with $h$ selected edges and size $k$ the cyclic factor is $k/h$. The intermediate couplings use the inverse matrices in [rules.py](rules.py). The full anticommutator on 58 common shapes gives 22,927 zero entries at each prime, before any cancellation within either part. The resulting total counts before positive hooks are
$$
\dim H(F_4)=883,\qquad \dim H(G)=123,\qquad
\operatorname{rank}T=115 .
$$

These ranks give a rational bound even without separate rational lifts of every intermediate class. Cancel the preserving unit pairs within each part over the rationals localized at 251. On the remaining free modules the cross entries reduce to the tested induced matrix. Cancel its unit pairs. Only even original lengths remain, so all residual differentials vanish, including those dropping closed excess. Positive hooks add even lengths. The independent calculation at 239 gives the same counts.

| Original length | Closed excess 0 | 1 | 2 | 3 | Total |
|---:|---:|---:|---:|---:|---:|
| 8 | 64 | 0 | 0 | 0 | 64 |
| 10 | 318 | 291 | 115 | 9 | 733 |
| 12 | 394 | 276 | 0 | 0 | 670 |

## Rank in the stable complex

First project the restriction $H(C)^*\to H(I)^*$ onto the one-pair complex. All its 883 open and scalar coordinates before the cross map are even and therefore lift, also after adjoining hooks. In length $Y=d$ the commuting projection records arbitrary even scalar traces. On three independent planes the orbit sums with at most three nonempty even blocks are a basis. Distinct-plane sums on four or more blocks vanish. They are realized by genuine closed identities by taking four symplectically self-adjoint paths in the Pfaffian and using the [distinct-plane recursion](../so_sp_product_map_20261221/THREE.md#nine-directions-and-a-tenth-test). For more blocks multiply and subtract mergers. Every ordering difference of singles in a trace is a split boundary. The calculation of symmetric powers with zero through three blocks gives the full remaining scalar dimension at each diagram, so restriction spans the scalar coordinates.

Next apply the odd substitution of a slot by an exterior pair. It commutes with marking and anticommutes with the join, as in the [one-pair homotopy](../so11_window_20261220/OPERATIONS.md#one-exterior-pair). On an open path of size $k$ insert the same cut as above with ordered output sizes $i,j$ such that $i+j=k+1$. The multiplier is $-ij$ times the parity sign of the initial endpoint. The two marked slots are antisymmetrized. On $L_k$ the result is $k$ times the corrected hook. Since $\delta L_k=2kB_k$, its cut is minus twice the same exterior-pair operation on $B_k$. This is the calculation in [project.cpp](project.cpp). It checks closure and removes the exact component of the hook coefficient by the stored section before evaluating the open component. For a preimage of open excess $p-2$ the correction is minus $(-1)^{p-2}$ times its product with the hook cut.

At each successive degree use only the previously produced classes with zero positive-hook component in this projection. The one-hook projection reaches the entire allowed rank 567, diagram by diagram. Indeed the leading coefficients are in the kernel of the cross map on that hook. The rank computation reaches this bound, so its kernel lifts over the local ring. On that kernel the zero-hook rank is 632 beyond the scalar inputs. This induction also justifies reduction of the projected columns when a chosen lift has a two-pair component. At higher closed excess the leading terms are length-eight classes tensored with the indicated positive quadratic hook. Restrict the corresponding product of stable dual circles, marking none of the positive hook. Every other term has lower closed excess.

There remain eight even coordinates from $G$ in length ten. They are the diagrams $FCC,FDAA$ in degree twelve and their six admitted one-box translations. Here letters denote row lengths $A=1,B=2,\ldots$. At degree twelve [extra.py](extra.py) checks the following complete compact weights by the four-path signed Pfaffian [split and commuting tests](../so_sp_product_map_20261221/THREE.md#all-three-neighbouring-spaces). The number of split functionals in the same calculation is increased from 440 to 680.

| Dotted-first weight | Diagrams | $\dim I^{10}$ | Split | With commuting coefficients | $\dim H^{10}(I)$ |
|---|---|---:|---:|---:|---:|
| $(0,0;6,3,3)$ | FCC | 263 | 150 | 160 | 10 |
| $(2,0;6,4,0)$ | GE, GDA, FEA, FDAA | 799 | 487 | 529 | 42 |

The split ranks are fixed by the preceding cohomology calculation. Joint minors modulo 1,000,003 therefore prove injection on the full weights. For the last degree, $H(G)$ in the total complex contributes its quotient by the cross image. Its even image starts at degree twelve. There are no smaller-degree even two-pair survivors. This subspace of the dual is preserved by the slot substitutions and translations, which act within each endpoint presentation. The [nonrow lowering identity](../so11_window_20261220/RANKS.md#saturation-by-actual-cycles) gives all six added boxes from these two lowest shapes. The restriction image contains the degree-twelve two-pair subspace by the joint tests and is preserved by the same operations, proving the remaining six ranks.

The entire deficit is one each at $EBBB,CBBBB,FBBB,ECBB,EBBBA$ in length ten. On the first two shapes the ideal dimensions five and two exceed the stable dimensions four and one respectively. These two kernel classes force the last three by the same nonrow identity applied in the kernel. This proves both bounds. The long exact sequence gives one odd finite class at length nine in each of these five diagrams and no others.
