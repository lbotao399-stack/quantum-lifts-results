# $SO(9)$ and $Sp(4)$ at every charge through level 31

[Predictions](REGISTRATION.md) · [Orthogonal calculation](../so9_window_20261221/README.md) · [Symplectic calculation](../sp4_window_20261221/README.md) · [First maps](FIRST.md) · [Products](SATURATION.md) · [Physical operators](PHYSICAL.md)

Take $Sp(4)=USp(8)$ in undeformed $\mathcal N=4$ Yang–Mills theory. Use the ordered relative supercharge and allow Laurent series in its loop parameter $\hbar$. At level $j=2(E+J_L)\le31$ include the unit, every jet and every length. The [first ranks](receipt.txt) at orthogonal lengths ten, twelve and fourteen give
$$
42\,325\,682-2(8\,363+13\,546+238)=42\,281\,388.
$$
There is no symplectic loss. The [unsigned dimensions](data/physical.csv.gz) differ classically at 2,486 of 59,914 physical positions. After the first maps they agree at every position, with 21,267 nonempty. No higher differential remains in this window.

| [Level](data/levels.csv) | Orthogonal classical | First rank | Orthogonal final | Symplectic classical and final | Classical discrepancies |
|---:|---:|---:|---:|---:|---:|
| 28 | 3,613,407 | 1,542 | 3,610,323 | 3,610,323 | 315 |
| 29 | 6,098,448 | 2,862 | 6,092,724 | 6,092,724 | 396 |
| 30 | 10,262,029 | 5,499 | 10,251,031 | 10,251,031 | 494 |
| 31 | 17,209,104 | 10,494 | 17,188,116 | 17,188,116 | 606 |

## One copy at level 30

Write transposed Taylor row lengths as $A=1,B=2,\ldots$ and put the letter count in the subscript. The [first maps](FIRST.md#upper-bounds) give
$$
GDD_{12}\ \xrightarrow{\,4\,}\ FCCB_{12}\ \xrightarrow{\,3\,}\ EBBBB_{12}.
$$
At $FCCB$ there are 73 copies, 69 in the stable trace span. The four incoming copies lie inside it. There remain $73-4-3=66$ copies, of which $66-(69-4)=1$ lies outside it.

In flavour-first order the orthogonal and symplectic leading weights are $(6,3,3;1,1)_{12}$ and $(5,2,2;2,2)_{11}$. Both give $(E;R_1,R_2,R_3;J_L,J_R)=(14;6,3,3;1,0)$. In this [full compact space](data/physical-compact.csv.gz) the multiplicity is $883-9-16=858$ for $SO(9)$ and 858 for $Sp(4)$. Exactly one highest copy on each side remains outside all proper products even after Laurent division.

## The comparison on operators

The [marked product calculation](SATURATION.md) gives the same kernel in the two groups. On the symplectic side 1,365 directions require division by $\hbar$ once. The [weight table](data/marked.csv.gz) gives
$$
44\,566\,382-2\,285\,064=42\,281\,318,\qquad
42\,281\,388-42\,281\,318=70.
$$
Thus identical protected trace expressions identify all but 70 components. The quotient has ten components at level 30 and sixty at level 31, spread over [46 weights and three compact representations](saturation.txt). The [physical calculation](PHYSICAL.md) uses the renormalized current, separated Ward identities and weak limits specified there. Neither the operator transport on the quotient nor S-duality at inverse couplings follows from the two weak limits.

## Reading the tables

The [native rows](data/native.csv.gz) give the dotted counts $n_+,n_-$, flavour counts $\theta_1,\theta_2,\theta_3$ and length $Y$ in 101,339 blocks for each group. A first map raises both dotted counts by one, lowers the three flavour counts by one and preserves length. Subtract each rank at both of its distinct endpoints. Sum over native rows with the same [physical charges](../../guide/reference.md), using $\Theta=\theta_1+\theta_2+\theta_3$,
$$
\begin{aligned}
2E&=\Theta+Y+2(n_++n_-), & 2R_I&=2\theta_I-\Theta+Y,\\
2J_L&=\Theta-Y+n_++n_-, & 2J_R&=n_+-n_- .
\end{aligned}
$$
The last two native columns count survivors outside the leading stable image. The [magnetic table](data/physical-magnetic.csv.gz) retains both adjacent spaces. The [compact table](data/physical-compact.csv.gz) resolves their highest weights. The [partner list](data/partners.csv) tests symplectic destinations.

## Replay

Run from this directory with assertions enabled, Python 3.10 or later, and the dependencies of the [orthogonal](../so9_window_20261221/README.md#verification) and [symplectic](../sp4_window_20261221/README.md#verification) calculations.

~~~sh
python3 -BS ../so9_window_20261221/audit.py
python3 -B ../sp4_window_20261221/run.py --audit
python3 -Bu probes.py
python3 -Bu compare.py
python3 -Bu diagonal.py
python3 -Bu deletion.py
python3 -BS saturation.py
python3 -BS physical.py
~~~

The [input hashes and rank list](receipt.txt), [projection tests](probes.txt), [four-plane ranks](diagonal.txt), [multiplication tests](deletion.txt), [Laurent comparison](saturation.txt) and [physical check](physical.txt) record the outputs. The final two commands use only the standard library and the committed tables. The [level-32 predictions](REGISTRATION.md#predictions) are separate.
