# Wrapped D3 states and the complete degree-eleven scalar block of SO(6)

At six colours the Pfaffian carries three units of scalar charge. The complete half-BPS block of charge eleven has four reflection-odd states. The wrapped-brane oscillator predicts fifteen two-point coefficients, one finite-colour relation among five trace products, and four protected polarized descendants. The prediction was fixed in a local Git commit before evaluating the native matrix entries. [Registration](REGISTRATION.md) · [Frozen matrix](prediction.json) · [Native coefficients](native.json)

## Finite-colour Hilbert space

In the native dotted-first charge $(0,0,11,0,0)$ the three scalar-plus-spin charges are $(11,0,0)$. Each equals its flavour count plus half the total dotted degree. Nonnegativity of the last two therefore excludes every derivative and both other flavours. The only admissible letter is the holomorphic scalar $\Phi=\phi^1(0)$, with $Q_0\Phi=0$. Every cochain is an invariant polynomial of degree eleven. In the physical state-operator correspondence these holomorphic highest weights have scaling dimension eleven by half-BPS shortening. We use the usual untwisted orientifold dual of $SO(6)$, with trivial NS and RR discrete torsion. [Native superfield](https://arxiv.org/abs/2209.06728) · [Orientifold and the wrapped D3 operator](https://arxiv.org/abs/hep-th/9805112)

The oriented Cartan blocks of $\Phi$ are $\left(\begin{smallmatrix}0&x_i\\-x_i&0\end{smallmatrix}\right)$ for planes $i=1,2,3$. The Weyl group permutes the planes and reverses an even number of signs. Every invariant monomial thus has all three exponents even or all three odd. Degree eleven forces all three odd. Pulling out $P=\operatorname{Pf}(\Phi)=x_1x_2x_3$ leaves a symmetric polynomial of degree four in the three squared coordinates. Restriction is injective by density of regular semisimple matrices. Conversely all such polynomials extend by the traces of even powers and $P$. The partitions $(4),(3,1),(2,2),(2,1,1)$ give the four dimensions. Every invariant from the standard $SO(7)$ block inclusion restricts to a reflection-even polynomial because a six-dimensional reflection followed by a sign on the seventh axis belongs to $SO(7)$. Hence all four finite-colour states are outside the stable image of that inclusion.

On the bulk side the orientifold projects the half-BPS fermion droplet. The even vacuum occupies levels $(4,2,0)$. One D3 wrapping $\mathbb{RP}^3$ gives the nontrivial torsion class. Its Pfaffian wavefunction shifts every occupied level by one. Multiplication by the even Vandermonde $\prod_{i<j}(x_i^2-x_j^2)$ converts each symmetric excitation into an antisymmetric three-particle Slater wavefunction. A partition $\lambda$ adds $2\lambda_i$ to the corresponding odd level. Three particles exclude the fourth-row partition. These are exact half-BPS oscillator states at finite flux. [Orientifold quantization](https://doi.org/10.1088/1126-6708/2005/08/005) · [Wavefunctions and the Pfaffian shift, §6](https://arxiv.org/abs/1303.7252)

| Occupations | Squared norm in units of the common scalar propagator to degree eleven |
|---|---:|
| $(13,3,1)$ | 778377600 |
| $(11,5,1)$ | 99792000 |
| $(9,7,1)$ | 38102400 |
| $(9,5,3)$ | 5443200 |

The Bargmann inner product of a monomial of degree $k$ with itself contributes $k!$ times the corresponding propagator power. Dividing each occupied factorial product by the vacuum factor $4!2!0!$ gives the table. For instance $13!3!1!/(4!2!0!)=778377600$.

## Predicted pairings and finite-colour relation

Use $P$ times the five trace products in the registered order. A part $2k$ means one ordinary defining trace $\operatorname{Tr}\Phi^{2k}$. Multiplying the three-particle wavefunction by each trace and reading the coefficient of each descending monomial gives the rows

$$
\begin{pmatrix}
16&48&32&48\\8&8&0&-8\\4&-4&8&-4\\4&0&-4&0\\2&-2&0&2
\end{pmatrix}.
$$

For the pairing of the first and second trace products the oscillator therefore gives

$$
16\cdot8\cdot778377600+48\cdot8\cdot99792000-48\cdot8\cdot5443200=135862272000.
$$

The native calculation uses all fifteen independent entries of a generic skew matrix. Signed perfect matchings give the fifteen Pfaffian terms. Closed matrix walks give each trace. In a monomial of the independent entries each exponent $k$ supplies $k!$ Wick pairings to the conjugate monomial. The five polynomials contain $45900,98235,79920,96285,91200$ monomials, with $104625$ in their union. Direct Wick contraction gives all fifteen symmetric entries of the registered matrix. Its rank is four. Its primitive null vector $(1,-12,12,32,-48)$ vanishes coefficient by coefficient on the full skew matrix. The entries reported here are the leading physical two-point coefficients with the common scalar propagator to the eleventh power factored out. [Oscillator expansion](bulk.py) · [Independent Wick calculation](native.py) · [Exact matrix](native.json)

## Perturbative protection of the polarized descendants

Polarize each scalar polynomial to flavour degree $(9,1,1)$ and take one translation in each dotted direction. The resulting weight is $(1,1,9,1,1)$ and the letter length is eleven. At first order, the incoming weight $(0,0,10,2,2)$ and outgoing weight $(2,2,8,0,0)$ both obey the charge selection rule. From order two onward an incoming weight has a negative dotted entry and an outgoing weight has a negative flavour entry.

The original half-BPS polynomials have closed completions. Holomorphic flavour polarizations and spacetime translations commute with the preserved supercharge on gauge invariants. Thus every indicated descendant has a closed completion as well. To test incoming images, specialize all three Cartan scalars to the same Cartan matrix, both first dotted jets to zero, and the mixed jet to that matrix. Flavour polarization contributes $11!/(9!1!1!)=110$. In the mixed derivative only terms with both derivatives on the same one of the eleven scalar factors survive. The specialized restriction is $1210$ times the original polynomial. The independent jet expansion gives that factor in every entry at six regular Cartan points and has rank four. [Specialized descendant evaluations](native.json)

In the native reflection-odd pagewise Cartan theorem, every perturbative image restricts to zero. Its application to the odd sector follows by multiplying by the closed Pfaffian, using the even trace-sector theorem, and cancelling the nonzero Cartan polynomial $x_1x_2x_3$. Therefore the incoming map has zero intersection with these four descendants. All four survive on the final formal page. Their physical interpretation is as symmetry descendants of the four half-BPS wrapped-brane states. The rank determination at the descendant weight covers this specified subspace. [Pinned Cartan theorem, reflection-odd sector](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md#reflection-odd-operators-in-the-even-orthogonal-groups)

From this directory, use the native production checkout at commit `c778cd7c3ceb72ad8082d791b2aee5f0df082164` and Python with `python-flint`.

~~~sh
python -B verify.py --production "$production"
~~~
