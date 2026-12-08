# Candidate-free quantum corrections in two complete charge blocks

The native degrees count the two dotted Taylor orders followed by the three theta multiplicities. At $SU(3)$ degree $(1,1,1,1,1)$ the classical dimensions by length $2,3,4,5$ are $4,6,20,5$. All 35 classes survive in the middle of the three allowed grades. At $SU(4)$ degree $(0,0,2,1,1)$ the dimensions by length $2,3,4$ are $1,2,3$. All six survive. Both classical spaces are images of stable trace cycles. [Prospective registration](REGISTER.json) · [Independent checks](data)

For a leading degree $(a,b,i,j,k)$, the correction at relative order $r$ has degree $(a+r,b+r,i-r,j-r,k-r)$ and length decreased by $r$. Nonnegative degrees give the exhaustive interval

$$
-\min(a,b)\le r\le\min(i,j,k).
$$

The algorithm starts at its left endpoint and includes every length and both charge-conjugation parities. In the table, stable cochains are oriented cyclic multitraces before finite-colour identities. Classical classes include the full weight multiplicity.

| Group | Native degree | Stable cochains | Finite cochains | Classical classes | Permanent classes |
|---|---|---:|---:|---:|---:|
| $SU(3)$ | $(0,0,2,2,2)$ | 159 | 113 | 23 | 23 |
| $SU(3)$ | $(1,1,1,1,1)$ | 199 | 177 | 35 | 35 |
| $SU(3)$ | $(2,2,0,0,0)$ | 10 | 10 | 2 | 2 |
| $SU(4)$ | $(0,0,2,1,1)$ | 12 | 12 | 6 | 6 |
| $SU(4)$ | $(1,1,1,0,0)$ | 5 | 5 | 3 | 3 |

## Finite-colour relations

Polarizing the repeated letters expresses a gauge-invariant polynomial as an invariant multilinear function of traceless matrices. Each defining colour index is paired with a dual index. The invariant endomorphisms of the tensor power are spanned by permutations, whose cycles give the traces. This also covers paired epsilon tensors in the adjoint sector. Graded symmetrization restores the original Bose and Fermi multiplicities. Tracelessness kills the single cycles of length one.

For each multitrace the first calculation expands every trace into the independent matrix entries and eliminates the last diagonal entry by tracelessness. It collects the commuting and exterior monomials with their signs. Two rational combinations have identical coefficient lists exactly when their difference vanishes. The matrix of dot products of these coefficient lists has the same kernel, since the diagonal pairing of a list with itself is its sum of squared rational entries. Its independent columns give the finite basis and all relations. [Polynomial calculation](cochains.py)

The independent calculation counts singlets of the symmetric and exterior powers of the adjoint by the Weyl character formula. At stable rank it also counts derangements of the labelled colour lines modulo permutations of identical letters, with a sign on exchanges of odd letters. Separate integral traceless-colour evaluations have full Weyl rank in every content. Substitution into these injective frames verifies the complete rational relation matrices. [Character counts, signed orbits and independent frames](review.py)

## Corrections and boundaries

In the order determined by the native degrees, the total differential has blocks $Q_0,Q_1,Q_2$ on and below the diagonal. The code checks its square on the full finite spaces. At the three-colour grades the sums of the individual block ranks are respectively $120,48,0$. At four colours they are $4,2$. Both computations include contractions between different traces.

To compute page $s$, solve the first $s$ coupled equations and project their **full kernel** onto the leading coefficient. For the incoming space, solve the lower $s-1$ homogeneous equations on every possible parent and take its image at the target grade. Quotient the first space by the second. Applying the differential to the stored lift of each representative and evaluating with the target duals gives the induced map. The data contain all free correction vectors, incoming images, representatives, duals and induced matrices. [Exact equations and lifts](filtered.py)

For an independent dimension check, the rank lost when dropping the leading variables from the coupled equations equals the codimension of the extendible leading space. The rank gained when the target rows are appended to the earlier parent equations equals the boundary dimension. These computations agree at every length and grade. Comparing the stable classical cycles with the finite boundaries gives a zero fortuitous quotient in every row of the table. [Three-colour certificate](data/su3.zip) · [Four-colour certificate](data/su4.zip)

## Reproduction

Install the pinned native package and build its kernels as in the [production checkout](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_independent_prime_20261118). From this directory use Python with NumPy, SciPy and python-flint. A single block takes only its group, native degrees, the library location and an output directory.

~~~sh
python -B pipeline.py --repository "$production" --group 'SU(3)' \
  --charge 1 1 1 1 1 --out "$scratch/block"
python -B replay.py --repository "$production" --scratch "$scratch/registered"
~~~

The full replay interrupts each producer after a durable checkpoint, restarts it, runs a separate trace-splitting implementation, and checks the mathematical output byte for byte. Four altered certificates per group are rejected. The current native library supplies orders zero through two. A charge interval requiring a higher kernel returns an explicit unknown result. [Replay driver](replay.py) · [Three-colour review](data/su3-review.json) · [Four-colour review](data/su4-review.json)
