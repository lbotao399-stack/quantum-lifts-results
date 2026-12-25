# Which primitive operators start as products?

[Quantum fortuity](../README.md) · [All 105 directions](../CENSUS.md) · [Undotted operators](UNDOTTED.md) · [Dotted operators](DOTTED.md) · [Exact ranks](classify.py) · [Replay](verify.py) · [Pins](inputs.sha256) · [Receipt](receipt.txt)

Consider the $\mathcal N=1$ four-colour theory with $\bar W=\operatorname{Tr}(X^3+Y^3+Z^3)/3$ at energy $8$ and spins $(1,0)$. Work in the ordered complex with the [regular colour comparison](../TRACE.md). A product of two surviving states cannot be primitive. A **classical** product can be the first term of a primitive state if its factors do not both survive.

At these charges the primitive fortuitous quotient has dimension 105. First take its undotted projection. Then take the first dotted projection of the kernel of that projection. All later terms are removed by translations. The dimensions below refer to these two successive projections. In each, intersect the surviving space with the span of ordinary products whose factors solve the equations through the stated order. A product here can be a linear combination of several factorizations.

| First visible row | Primitive | Classical product | Both factors pass the first differential | Both survive |
|---|---:|---:|---:|---:|
| Undotted | 85 | 27 | 9 | 0 |
| One dot of each sign | 20 | 8 | 0 | 0 |
| Total | 105 | **35** | **9** | 0 |

The difference $35-9=26$ measures the need for a factor lost at first order. The [18 undotted differences](UNDOTTED.md) and [eight dotted combinations](DOTTED.md) attain it. The other nine are the [two-loop dressings](../BIRTH.md). Of the 105, the remaining 70 cannot be produced even from arbitrary sums of such classical products on their first visible row.

Having a higher-colour ancestor through a given order is a different test. Of the 105 reductions, 13 admit a tree ancestor and 11 admit one through first order. **Exactly nine** of the 13 admit a classical product presentation. All nine pass both first-order tests. The two other directions admitting a first-order ancestor are the [single-trace sums](../MATCHING.md). Both remain independent after adjoining all classical products and translations.

The [16 completed operations involving both pairing orders](../massey/SECOND.md) intersect the 35 product reductions in dimension ten. Nine are undotted, and one is the common value of all three squared-flavour operations on the next row. The six mixed operations on that row give independent directions outside the classical product space. Thus these constructions together give
$$
 35+16-10=41,\qquad 41+2=43
$$
independent directions on the successive projections including the two single-trace sums. This is a description of part of the existing 105. In particular the seven later terms of the completed operations do not increase the count of leading reductions that first fail to extend at second order.

## What was divided out?

Use $p$ for the number of derivatives of each dotted sign. At grade seven, row $p$ has $7-p$ letters and $9-3p$ scalar slots. Restore $(\hbar c_1/c_0)^p$ on each rational row as in the [ordered equations](../CENSUS.md#the-ordered-matrix), with $\hbar$ the loop parameter and $c_0,c_1$ the native tree and triangle coefficients. The outgoing direct $Q_2$ is zero by the slot bound. All powers of $\hbar$ are invertible in the survivor calculation.

On each row use the space $Z$ of projections of *complete finite cycles* starting there. Divide by $D$, the span of spin relations, identities, projections of extending states, proper products of survivors and translations. On row one include universal cycles whose row zero is a finite identity. Every finite boundary lifts to a word boundary. The [earlier independence and later translation tests](../CENSUS.md#removing-all-proper-products) ensure that no cancellation among completed products changes this denominator.

For a space $P$ of trial leading columns measure the intersection in the quotient by $D$. Its dimension is
$$
 \dim\big((Z+D)/D\big)
 -\dim\big((Z+D+P)/(D+P)\big).
$$
The [calculation](classify.py) also carries coordinates for an independent basis of the surviving quotient while reducing every column of $P$. It takes the actual intersections of those returned spaces. Both methods agree. The product spaces at tree and at first order are obtained from all binary splits and all lower kernels. Adding translations of arbitrary tree cycles gives no further product reductions. For tree and first-order ancestors allow every universal correction through the required order with the initial row fixed, modulo $D$. The [exceptional shifted match](DOTTED.md#an-ancestor-starting-in-an-identity) starts one row earlier.

| $p$ | Charge conjugation | Phase | Multiplicity | Primitive | Classical product | Factors through first | Tree ancestor | Ancestor through first | Both classical tests |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | $-$ | 000 | 1 | 6 | 3 | 0 | 0 | 0 | 0 |
| 0 | $-$ | 111 | 1 | 13 | 6 | 3 | 4 | 4 | 3 |
| 0 | $-$ | 222 | 1 | 9 | 0 | 0 | 0 | 0 | 0 |
| 0 | $-$ | 120 | 6 | 9 | 3 | 1 | 1 | 1 | 1 |
| 0 | $+$ | 111 | 1 | 3 | 0 | 0 | 3 | 1 | 0 |
| 1 | $-$ | 000 | 1 | 5 | 2 | 0 | 0 | 0 | 0 |
| 1 | $-$ | 111 | 1 | 3 | 0 | 0 | 0 | 0 | 0 |
| 1 | $-$ | 120 | 6 | 2 | 1 | 0 | 0 | 0 | 0 |

The [phases](../CENSUS.md#trace-identities-and-spin) count each scalar minus its dual modulo three. Entries are per permutation. The final column is unchanged if either or both tests also require the first equation. Only sectors with nonzero primitive space are listed. These ranks give neither a preferred splitting of the two projections nor a nonperturbative protection test.

Run `python3 -B composites/verify.py` from the quantum fortuity directory with Python 3.13, python-flint and assertions enabled. The [census](../CENSUS.md) supplies the completeness of the two projections. The replay reconstructs all eight nonempty blocks, all product and ancestor tests, and the displayed representatives.
