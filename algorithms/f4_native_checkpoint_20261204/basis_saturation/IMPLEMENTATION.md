# Bounded assembly and exact certificate implementation

The [candidate audit](CANDIDATE_AUDIT.md) and [prospective plan](plan.json)
fix the mathematical domain, coefficient-one product and candidate order.
The compiled opening source is the separately frozen and independently
validated native kernel. This continuation changes no colour or Taylor
convention and does not execute the historical excluded projector path.

## Gram product derivative without a normalization change

`arithmetic.py` computes exactly the declared product of the three-by-three
and four-by-four Gram determinants, with entries `Tr26(X_i X_j)`. Each
determinant and cofactor is an integer permutation sum reduced modulo the
prime. The derivative of its `(i,j)` entry under varying the native colour
of `X_k` is the sum of `delta(i,k) Tr26(T_a X_j)` and
`delta(j,k) Tr26(X_i T_a)`. Multiplying by the cofactors gives the two
contributions from the symmetric Gram entries. The ordinary product rule
then multiplies each determinant derivative by the other determinant.
There is no inverse determinant, division by 2, or normalization of a trace.

Forty independent controls expand the two determinant permutation sums in
ordinary dual numbers at eight native coordinates of each of the five
assignments. This control uses no cofactor formula. The original coefficient
one is retained even if it is a nontrivial multiple of a separately
normalized epsilon-trace recipe; the runner does not identify or rescale
those two presentations.

## Complete native vectors and identities

Each candidate returns five complete 208-coordinate gradients in the
registered order. For every candidate at every point the runner separately
evaluates its scalar, checks all four homogeneities, nine off-diagonal
highest-weight identities, the degree-fourteen Euler identity and all
52 native gauge tangents. Every commutator used to recover a tangent is
reconstructed in all 676 matrix entries. This coefficient recovery is only
an exact representation in the unchanged full 52-dimensional Lie algebra;
it removes no physical direction.

The primary data are saved as little-endian unsigned-16-bit vectors in
gzip blocks of at most 32 candidates. Each block retains its exact candidate
IDs, scalar values, nonzero counts, raw and compressed hashes. Failed or
dependent candidates are not removed. Resume requires the exact frozen
candidate prefix and authenticates every stored block before numerical work.
Only one native worker is used; its five point caches each have the fixed
16000-matrix threshold and the whole process has the stated 2 GiB bound.

## Exact ranks and a different decisive check

The runner uses FLINT modular elimination on every complete 1040-coordinate
sample vector. It checks the rank after at most 128 new candidates and at
each stage boundary. A nonzero rank minor selects actual candidate rows and
actual native derivative coordinates. The full selected minor and its
inverse are saved at each stage boundary. The initial run deliberately stops
after two candidates; subsequent stages stop at the registered resource
bound or the unchanged scientific stopping condition.

The verifier imports no elimination library. It independently extracts the
minor from the retained native vectors and checks **every entry** of both
matrix products with its saved inverse. It also reconstructs **every entry
of every sampled candidate row** from the selected rows using those exact
functional coordinates. These checks prove the recorded sampled-matrix rank
without reusing the producer's elimination implementation.

For rank at most 704 and prime at most 1013, every integer product sum is
bounded by `704 * 1012^2`, which is strictly below the signed-64-bit limit.
Each matrix product is reduced before the next one. The verifier therefore
uses exact integer NumPy arithmetic, with no floating point tolerance.

All candidate polynomials have integral native definitions. A nonzero
modular evaluation minor proves characteristic-zero independence of those
polynomials. Reaching 704 additionally uses the unchanged complete native
character upper bound to prove terminal-basis saturation and frame
injectivity. A smaller sampled rank proves only that many independent
cochains; it is not a polynomial-span upper bound. The separately budgeted
second-prime replay tests the selected independent recipes in the same five
point frame and preserves any prime-specific rank drop.

Neither terminal saturation nor this implementation alone completes L-C04:
the independent third-jet, two-odd and middle spaces, complete incoming and
outgoing maps, and all homogeneous corrections remain separate obligations.
