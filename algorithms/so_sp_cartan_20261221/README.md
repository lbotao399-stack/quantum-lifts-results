# A three-flavour test of BPS S-duality

[Trace calculation](RADIAL.md) · [Independent group integrals](THREE.md) · [Two-direction identity](TWO.md) · [Physical scope](PHYSICAL.md) · [Exact matrices and harmonic operators](results.json)

In undeformed four-dimensional $\mathcal N=4$ super Yang–Mills take three holomorphic scalars $x_1,x_2,x_3$. In the [Gram determinant convention](../../notes/Gram_determinants_commuting_schemes.tex), $T_{ij}=B(x_i,x_j)$ uses the invariant bilinear form $B$. Each entry is a polarisation of the dimension-two half-BPS operator. Take the chiral product

$$
\det T
=T_{11}T_{22}T_{33}+2T_{12}T_{23}T_{31}
-T_{11}T_{23}^2-T_{22}T_{31}^2-T_{33}T_{12}^2.
$$

Use the free radial inner product on cohomology of the leading interacting supercharge $Q_0$. The brackets below mean the harmonic representative, orthogonal to all classical boundaries. Divide its squared norm by the cube of the squared norm of $T_{11}$. This removes the common scalar propagator and the choice of scale of $B$.

| Gauge group | $\displaystyle\frac{\|[\det T]\|_0^2}{\|T_{11}\|_0^6}$ | First value |
|---|---|---|
| $SO(2n+1)$, $n\ge3$ | $\displaystyle\frac{3(n-2)(n-1)(n+1)(2n-3)(2n+3)(2n+5)}{n^2(2n+1)(4n^3-15n+1)}$ | $99/56$ |
| $Sp(n)=USp(2n)$, $n\ge3$ | $\displaystyle\frac{3(n-2)(n-1)(n+2)(2n-1)(2n+3)(2n+5)}{n(2n+1)^2(2n^3+3n^2-6n-4)}$ | $4950/2891$ |
| $SU(N)$, $N\ge4$ | $\displaystyle\frac{3(N-3)(N-2)(N+2)(N+3)}{(N-1)(N+1)(N^2-3)}$ | $84/65$ |

For the first two rows, subtracting the symplectic answer from the orthogonal answer gives

$$
\frac{36(n-2)(n-1)(2n+3)(2n+5)(4n+1)}
{n^2(2n+1)^2(4n^3-15n+1)(2n^3+3n^2-6n-4)}>0.
$$

In particular $(99/56)/(4950/2891)=413/400$. The class is present in **both** theories. The raw free norm before removing boundaries agrees in the two groups. The projections differ.

The [weak-cusp argument](PHYSICAL.md) identifies the leading values for the chiral product under the stated assumptions. Exact S-duality would require a nonconstant normalised product norm. The two weak limits concern distinct cusps. They neither disprove physical duality nor imply an instanton lift.

## What agrees

For gauge averages of commuting scalar directions, each adjoint Cartan entry pairs two Cartan directions with the common covariance stripped off. With the two fixed axes on one side and arbitrary Cartan directions on the other, the [two-column moments agree in every degree](TWO.md). The three [prospective tests](https://github.com/lbotao399-stack/quantum-lifts-results/blob/dc0f4c59abf466989c3e6a0cb770ae28b348d8ec/algorithms/so_sp_cartan_20261221/REGISTRATION.md) give the following results in both groups.

| $n$ | Powers | Joint moment |
|---:|---|---:|
| 3 | $(4,4)$ | $116713/350350$ |
| 4 | $(6,4)$ | $60941983/102918816$ |
| 5 | $(6,6)$ | $444854004911/1398152115360$ |

At degree six the [complete difference of the Cartan moment tensors](THREE.md#the-first-difference) is a sum of squares of three-row minors. The three-direction test was exploratory. Its discrepancy was found after registration.

## Verify

In this directory use Python 3 with python-flint and SymPy. The command reads the [recorded data](results.json) and compares every entry.

~~~sh
python3 -B verify.py
~~~

[Execution record](receipt.txt) · [Trace contractions](radial.py) · [Haar projection](angular.py) · [Rank-dependent null spaces](three.py) · [Conditional moments](conditional.py) · [Independent frame calculations](frames.py)
