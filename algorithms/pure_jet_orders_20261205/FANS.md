# Native fourth and fifth trace actions with dotted input jets

In the relative $SU(N)$ Taylor complex, $Q_n$ contracts $n+1$ input letters along the interaction path of the order-$n$ fan. It leaves the two differentiated endpoint fields. For an undecorated input, integrating the native fan measure gives

$$
\left[\prod_{j=1}^{n-1}
   \frac{1}{n-j+1}\frac{1}{j(j+1)}\right]
   \int_0^1 y^{n-1}(1-y)\,dy
=\frac{1}{(n!)^3(n+1)}.
$$

The two factors in each product term integrate the odd- and even-numbered resistance variables. The last integral is over the remaining triangle after integrating its first coordinate. In the repository's $Q_1$ convention the coefficient per path paired with its reverse is

$$
\frac{(-1)^{n+1}2^n}{(n!)^3(n+1)}
=1,\ -\frac16,\ \frac1{108},\ -\frac1{4320},\ \frac1{324000}
\qquad(n=1,2,3,4,5).
$$

For dotted input jets, expand the two endpoint displacements $x_1(r,z),x_{n+1}(r,z)$ of the native kernel in the original spoke displacements $z_j$. On each interval the monomial integral is $u!v!/(u+v+1)!$ for $r^u(1-r)^v$. On the triangle the integral of $x^u y^v(1-x-y)^w$ is $u!v!w!/(u+v+w+2)!$. Splitting each input derivative between the endpoints and expanding the $n$ antisymmetric dotted contractions gives the complete rational action for every finite input word. [Source kernel and endpoint positions](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex#L4547) · [Native path convention](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_j34_20261118/third_action_rules/qn_sp_bmn_exact.py) · [Exact Taylor integrals](fan_moments.py)

For each of the three flavours, the $n$ edge differences must use distinct input vertices. Once the one unused vertex is fixed, the edges to its left select their left vertex and the edges to its right select their right vertex. Any surplus flavour belongs to an endpoint field. For each colour edge the trace part of the $SU(N)$ completeness relation drops out of its commutator. Cutting or joining the remaining fundamental traces and retaining every exterior permutation sign then gives the native cyclic multitrace. [Trace action](fan_action.py)

## Two exact finite-colour coefficients

The native letter $(a,b,t)$ has divided dotted Taylor orders $a,b$ and ordered flavour subset $t$. For $j=0,\ldots,n$ use the letters with $t=\{0,1,2\}\setminus\{j\}$, one plus derivative at $j=0$ and one minus derivative at $j=n$. Append the spectator $(1,0,\varnothing)$ and give the canonical cyclic word coefficient one. The following entries are the coefficients of the ordered output trace $((0,n+1,\varnothing),(1,0,\varnothing),(n+1,0,\varnothing))$.

| Order | Coefficient at defining dimension $N$ | At $N=3$ | Nonzero trace coordinates |
|---:|---:|---:|---:|
| 4 | $-16-(2392N^2+116N^4)/315$ | $-3996/35$ | 16 |
| 5 | $-(7776N+1586N^3+41N^5)/315$ | $-8457/35$ | 19 |

The independent calculation uses all $120$ and $720$ ordered paths, respectively, with reversal weight $1/2$. For the input flavours it takes a signed incidence determinant. It expands each endpoint current in ordinary monomials and contracts the defining matrix units $E_{12},E_{23},E_{31}$ around the input traces. An unconstrained colour index supplies a factor $N$. On a single input trace there is one nonempty output trace. Each of the $n$ edge contractions changes the number of traces by one, so its number of closed empty traces lies among $n,n-2,\ldots,0$ or $1$. At each order there are at most three permitted powers. Evaluations at $N=3,4,6$ reproduce the independently constructed polynomial on every coordinate. [All colour polynomials](data/fan-polynomials.json) · [Matrix-unit construction](review_fans.py) · [Independent endpoint integrals](review_fan_moments.py)

## Nilpotence and a finite-rank relation

At $N=3$, the order-$n$ coefficient of $Q^2$ vanishes on each complete input word above. The summands are ordered by the first action on the source.

| $n$ | Nonzero coordinates in the successive compositions | Distinct coordinates tested | Residuals if $Q_n$ is omitted |
|---:|---|---:|---:|
| 4 | $60,427,231,438,197$ | 456 | 217 |
| 5 | $78,522,783,763,647,343$ | 1047 | 367 |

Split the canonical source trace into its first three single letters and the remaining word. Antisymmetrize four outgoing fundamental colour indices. Closing the cycles with the graded permutation signs gives the polarized fourth trace identity, zero at three colours. Its $11$ terms at order four and $6$ terms at order five give zero under the respective $Q_n$. At four colours the two images have $16$ and $19$ nonzero coordinates. The first ordered coefficients are $6544/945$ and $3776/147$. The independent matrix-unit construction includes all inter-trace contractions. [Trace identities and original coordinates](data/fan-identities.json) · [Verification](review_fan_identities.py)

From this directory, using the [pinned native calculation checkout](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164) as <code>production</code>, run

~~~sh
python -B review_fans.py --repository "$production" --out "$scratch/fan-polynomials.json"
python -B review_fan_identities.py --repository "$production" --out "$scratch/fan-identities.json"
cmp "$scratch/fan-polynomials.json" data/fan-polynomials.json
cmp "$scratch/fan-identities.json" data/fan-identities.json
~~~
