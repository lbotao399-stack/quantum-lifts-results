# Why the compact solve determines every original equation

The production prime is $p=1000033$. The symbols $O_0,y,z,Q_0,Q_1,Q_2$ have the definitions and the sign conventions of the [coupled-rank calculation](https://github.com/lbotao399-stack/quantum-lifts-results/blob/65b036868ae6519dc291f2a1d9dd02ee98650314/algorithms/su3_coupled_rank_20261205/README.md). The order-one and order-two source coordinates are ordered exactly as in the [native recipes](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_independent_prime_20261118).

## Full augmented upper bound

The two equations are

$$
Q_0 y = -Q_1 O_0,\qquad Q_1 y + Q_0 z = -Q_2 O_0 .
$$

Apply the cited rational theorem to the **full** relative holomorphic Taylor complex in the odd charge-conjugation sector. In the sectors of $y$ and $z$, the dimensions are $28311,49328$ and the two classical ranks are $18003,32144$. Every homogeneous first correction extends. The argument uses the vanishing Cartan image and the four reverse Taylor operations on the remaining one-dimensional class. The homogeneous joint dimension and the coefficient rank over the rationals therefore equal

$$
(28311-18003)+(49328-32144)=10308+17184=27492,
$$

$$
28311+49328-27492=77639-27492=50147.
$$

The inhomogeneous statement is essential. The same theorem uses existence of a rational lift of this particular $6139$-term $O_0$. Thus adjoining the column $(-Q_1 O_0,-Q_2 O_0)$ leaves the rank equal to $50147$. Every application of a linear evaluation map to the target gives augmented rank at most $50147$.

The [prime-lift proof](https://github.com/lbotao399-stack/quantum-lifts-results/blob/65b036868ae6519dc291f2a1d9dd02ee98650314/algorithms/su3_coupled_rank_20261205/PRIME_LIFT.md) establishes that these recipes reduce at this prime. In each evaluation, lift the first two diagonal entries of every colour matrix to integers and set the last diagonal to the negative sum. Lift the off-diagonal entries and each exterior coefficient to integers. The projector factors divide by $n(w+s+n)$ with $1\leq n\leq12$, $0\leq w\leq12$, $s=1,2$. Each of the factors $n$ and $w+s+n$ is at most 26. Taylor factorials, derivative and colour factors in $Q_1 y$ are units since the input has at most two dotted derivatives. The direct sources have denominators $630$ and $45$. No division by $p$ occurs. Consequently all minors of order $50148$ of the evaluated augmented system vanish modulo $p$. This step requires no assertion about denominators of an unknown solution.

## Native lower bound, normalized equations and reversal

The stage metadata fix the original pivot variables, target order and rank increments. Use each increment as a proposed number of initial evaluation rows. No archived coefficients of a solution enter this construction.

1. Build all variable images and the two signed source images from the native rules. On every proposed row evaluate every incident variable and the signed source. An absent profile has zero action in the corresponding target.
2. Eliminate all earlier pivots using the newly computed normalized stages in their forward order. Form the square on the prescribed new pivots and invert it. Verify the identity on those pivots and compare the freshly normalized row and column hashes, including the signed right-hand side, to the original ZIP. The zero-rank stage contributes the empty square with determinant one.
3. The full selected minor is the product of the square determinants in stage order. Subtracting earlier normalized equations is determinant preserving. In that order the resulting square is block upper triangular. Including all 50 stages gives rank $18003+32144=50147$ and determinant $926115$ modulo $p$. Every factor is recorded.
4. Each selected row has a distinct pivot. These $50147$ rows are independent on the coefficient columns alone. The augmented upper bound forces them to span **all** $100307$ augmented rows. This certifies the $100307-50147=50160$ additional rows, including the entire final target and its right-hand side. The inference would fail if the augmented bound, invertibility or any required projection identity were missing.
5. Set all $27492$ free values arbitrarily. In reverse stage order set every pivot to the normalized right-hand side minus its row evaluated on the other coordinates. This recovers the $77639$ native coefficients, with no change to the historical pivot gauge. The historical gauge leaves 293 first-order coordinates and 27199 second-order coordinates free. The fibre dimensions $10308$ and $17184$ describe the projection to first order and the fixed-first-order fibre. The historical pivots mix the orders.

The proof concerns this fixed prime, representative, native input ordering, sectors and gauge. The rank theorem and the unit-denominator argument are prior inputs. No extrapolation to a different representative or to arbitrary primes is used.

## Evaluating the projected action

The native projection preserves each multiset of letter shapes. A shape records the number of flavour indices and the total dotted degree. Hence projection commutes with separating shapes. The charge projection is the original unnormalized $1-C$. The source is checked against the 6139 canonical terms and its two variations against all 213104 and 23055 rational coefficients of the archive. The right-hand sides carry a minus sign.

The finite checks in `ward.py` commute each positive and negative simple flavour generator and both dotted generators through the local rules. They cover classical letters through dotted degree four, first-order pairs through total degree two and second-order triples at degree zero. The numbers of equations are $714,5190,2058$. They are equations of rational tensors in ordered slots. The generators are even and preserve every slot parity, so exchanging the action through the graded permutations and the colour contractions introduces no extra signs. The three raising generators also annihilate $O_0$ exactly. These checks justify projecting the action rather than projecting each seed separately. The source variations are already highest.

For a fixed ordered list of shapes, write $H$ for the matrix whose rows are highest tensors in the original weight basis. Write $G$ for the diagonal matrix of that basis's squared lengths. Flavour exterior basis elements have unit length. On a dotted Taylor slot $(a,b)$ the squared length is $\binom{a+b}{a}$. Indeed the raising coefficient is $a+1$, the reverse lowering coefficient is $b$, and

$$
(a+1)\binom{a+b}{a+1}= b\binom{a+b}{a}.
$$

Thus opposite root operations are adjoints. On a dominant weight the extremal projector keeps the highest subspace and kills the sum of the lowered subspaces. Equivalently it is the orthogonal projection

$$
H^{\mathsf T}(H G H^{\mathsf T})^{-1} H G.
$$

This follows over the rationals from the adjoint identity and the defining projector relations. The root factors are integral at $p$ in the stated sense. The equality of the highest-space dimension at $p$ follows from the Weyl count and the full independent candidate set. For the dotted part one can also use that the total degree is at most four, where every spin string splits at this prime. Each Gram inverse exists in the recorded run. Equivalently the rational projector is an idempotent with denominators prime to $p$, so its reduction has the same rank. It fixes the independent candidate rows, and its self-adjointness descends. This uniquely determines the displayed formula over the finite field.

The construction uses determinant tensors, fundamental–dual pairings and unpaired highest indices for flavour. A two-index slot missing flavour index $i$ carries the dual sign $(-1)^i$ for zero-based $i$. The dotted rows are an exact nullspace of the raising operation. `shape.py` checks both the ambient weight count and the independent row count by the alternating Weyl sum from `scan.py`. It then verifies the dual pairing is the identity on every target. In `topo.cpp`, cyclic rotations and permutations of complete traces carry their Koszul signs. The slot projector commutes with these identifications by equivariance. Shared partial matrix products are evaluated on the original traceless frames and multiplied in the exterior algebra. Each common cyclic pattern is evaluated once per input tile. The resulting highest tensors are contracted with the dual coefficients of every incident source.

## Integer arithmetic and peak memory

Represent field elements internally by balanced integers from $-500016$ through $500016$. Residue conversion and the on-disk normalized hashes restore the original nonnegative convention. The colour trace has nine products per term. There are at most $\binom84=70$ exterior splittings of a fixed coefficient. The largest raw weight has 4536 slots of assignment data and each highest-coordinate contraction uses at most 275 terms. In forming grouped coefficients the implementation reduces every 4096 contributions. Conservative integer magnitude bounds for the respective sums are

$$
9\cdot70\cdot500016^2,\quad4536\cdot500016^2,\quad
275\cdot500016^2,\quad4096\cdot500016\cdot1000032+500016.
$$

Each is below $2^{53}$. The output accumulators reduce every 3000 patterns, with $3000\cdot500016+1000032<2^{31}$. Matrix multiplication in the elimination has inner dimension at most 4000 and magnitude at most $4000\cdot500016^2+500016<2^{53}$. Hence the binary64 products and integer sums are exact. Rounding a quotient merely chooses a multiple of $p$ to subtract. The input and that multiple lie below $2^{53}$. The back substitution uses signed 64-bit integers with bound $77640\cdot1000032^2<2^{63}$. There is no tolerance comparison.

The reducer processes at most 1430 independent equations per panel. It streams earlier stages in strips of 640 variables, stores the normalized chart transposed as signed 32-bit integers and writes the historical hashes in row-major order. Its recursive inverse uses a Schur complement and verifies each pivot column. The coefficient array and all intermediate solve files are regenerated in the local work directory. The archive contains reproducible witnesses and the complete comparison to the original digests. The chart files themselves are generated locally on replay.
