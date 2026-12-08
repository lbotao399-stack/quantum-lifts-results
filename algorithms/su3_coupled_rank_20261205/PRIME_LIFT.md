# The rational correction in the original elimination gauge

For the level-30 $SU(3)$ representative R-007, prescribe zero on the 27492 free coordinates in the original coupled elimination. The unique rational first correction has exactly **28018 nonzero coefficients**. All 28018 are distinct. At least **21585** coefficients of the second correction are nonzero. [Native vectors and bounds](data/prime-lift.json)

The coupled equations for the first and second corrections $y,z$ have rational rank 50147 and admit a rational solution. Their original 50147 pivot columns are independent at each production prime $1000003,1000033,1000037$. The three calculations use the same ordered source recipes and free indices. Independence at one prime already makes these columns a basis of the rational image. Hence setting the free coordinates to zero determines one rational pair $(y,z)$. [Rational rank and existence](README.md) · [Original prime solves](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_j30_third_prime/postsolve.py) · [Native source ordering](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_j30_source_audit/compare.py)

At each prime choose independent target evaluations on these columns. Lift the first two diagonal entries of each traceless colour matrix to integers and set its last diagonal entry to minus their sum. The native trace rule then reduces to the production action. The extremal projector divides by factors $n(w+s+n)$, where $n$ counts root raisings, $w$ is the nonnegative root weight and $s$ is one or two. Here $n,w\leq12$. The first quantum action on $y$ has at most two input dotted derivatives. Its Taylor factorials, derivative denominators and colour factors are units at all three primes. The direct first and second sources have coefficient denominators 630 and 45. [Projector](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync/full_extremal.py) · [Native coefficient rules](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-protected/q1d_exact.py)

The selected square has determinant a unit at its prime. Cramer's rule puts all pivot coefficients in the rationals with denominators prime to that prime. Their reductions solve the same invertible square as the archived particular. Thus all three archived vectors are reductions of the **same** rational pair, including when their target evaluation points differ. The same argument with arbitrary prescribed free residues gives exactly $p^{27492}$ lifts of each solution from $p^k$ to $p^{k+1}$ for each of the three primes $p$ and each integer $k\geq1$.

The product of the primes is $1000073001431003663$. Reduction there gives 28018 distinct nonzero residues among 28311 first coordinates. The other 293 first coordinates are prescribed zero. The second correction has 27199 prescribed zeros and 544 further pivot coordinates that vanish in these reductions. Their rational values remain undetermined by those zero residues.

## Coefficient heights

For a reduced fraction $n/d$ with $d>0$, its height is $\max(|n|,d)$. The three-prime congruences rule out height at most 707132590 on 10833 first and 8438 second coefficients. The bound concerns this original choice of the free coordinates. [Reconstruction](prime_lift.py)

Write each correction using its own least common positive denominator. Its common height is the maximum of that denominator and the absolute integer numerators. The first and second common heights are at least **26995240989126238** and **27625888766322765**, respectively.

To verify each bound, take the 40 indicated native coefficients. Their integer numerators are congruent to the common denominator times their respective residues modulo the product of the primes. The stored 41 integer rows satisfy these congruences. Their absolute determinant is the fortieth power of the modulus, the index of the congruence lattice, so the rows span it. In any nonzero integer combination, project orthogonally to the span of the rows preceding the last nonzero coefficient. The squared norm is at least the smallest squared Gram–Schmidt length. Each squared length is the ratio of successive leading Gram determinants, starting with determinant one. The squared norm of the vector of the denominator and the 40 numerators is at most 41 times the squared common height. Fraction-free integer elimination verifies both bounds and rejects a changed lattice entry. [Integer bases](data/prime-lattices.json.gz) · [Independent check](check_prime_lift.py) · [Receipt](data/prime-lift-review.json)

From this directory, after fetching the pinned calculation commit, run

```sh
python -B prime_lift.py
python -B check_prime_lift.py
```
