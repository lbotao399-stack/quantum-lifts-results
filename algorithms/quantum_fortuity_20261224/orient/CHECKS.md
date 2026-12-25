# Macdonald characters and the neutral current test

[Four-dimensional result](SPIN.md) · [Orientation gauging](README.md) · [Initial questions](TEST.md) · [Receipt](receipt.txt)

## The two components of the gauge integral

Use the [Macdonald letters](SPIN.md#two-bounds-on-r) and $m=n-2$. In an odd dimension the determinant-minus component is the negative of the connected group. For $n=2l$ even its generic defining eigenvalues consist of $1,-1$ and $l-1$ reciprocal pairs $z_i,z_i^{-1}$. In the Weyl integration formula the Jacobian between distinct rotating planes gives the roots $\pm e_i\pm e_j$ in orthonormal weight coordinates. Mixing a plane with the two fixed axes gives
$$
 (1-z_i)(1+z_i)(1-z_i^{-1})(1+z_i^{-1})
 =(1-z_i^2)(1-z_i^{-2}).
$$
The remaining constant cancels on normalizing the integral of one. This is the $C_{l-1}$ denominator. The connected even group uses $D_l$ and the odd group uses $B_{\lfloor n/2\rfloor}$.

[macdonald.py](macdonald.py) integrates symmetric quark and signed exterior vector powers. The vector uses the second exterior power of the defining colour eigenvalues, including their signs. It extracts the indicated $USp(2m)$ highest weight with the full flavour Weyl denominator. At $n=5,6,7$ the following polynomials agree in all three computations. The second column gives the Schur weight. Reflection means the trace with reflection inserted, before averaging the two columns.

| Flavour | $h$ | Connected | Reflection |
|---|---:|---|---|
| $(1^m)$ | $m/2$ | $0$ | $0$ |
| $(1^m)$ | $m/2+1$ | $-t^{m/2}(t+q)$ | $t^{m/2}(t+q)$ |
| $(2^m)$ | $m$ | $t^m$ | $t^m$ |
| $(2^m)$ | $m+1$ | $qt^m$ | $qt^m$ |
| $(2^m)$ | $m+2$ | $2qt^{m+1}+2q^2t^m$ | same |
| $(2^m)$ | $m+3$ | $qt^{m+2}+5q^2t^{m+1}+4q^3t^m$ | same |

These are checks at three dimensions. For the coefficient needed for the neutral spin there is also an all-rank calculation.

## Four copies at the smallest t power

At $q^3 t^m$ in $(2^m)$ exactly $2m$ quarks occur. All their flavour boxes survive. There is no gaugino from the $-t/(1-q)$ tower. Write $V$ for the defining colour space, $A=\Lambda^2V$ and $S_\lambda$ for a Schur functor. Cauchy decomposition on the positive flavour half gives the quark representation
$$
 S_{(2^m)}(V\oplus qV\oplus q^2V\oplus q^3V)
$$
through degree three. A product of representations below means their tensor product. The remaining signed exterior series through that degree is
$$
 1-qA+q^2(\Lambda^2 A-A)
    +q^3(-\Lambda^3 A+A^2-A).
$$
The three terms at degree three have three, two and one vector letters.

Separate the undifferentiated quarks, of diagram $\mu=(2^{m-b-c},1^b)$. The complement in the rectangle, rotated by $180$ degrees, has diagram $\theta=(2^c,1^b)$. The skew Schur function equals that of $\theta$, by duality inside a rectangle. Thus there are $k=2c+b\le3$ differentiated quarks. Take the coefficient of $q^3$ after multiplying the signed exterior series by the entry below and $S_\mu V$. The four count columns resolve the signed $O(n)$ singlets by number of vector letters.

| $\theta$ | Differentiated factor through degree three | 0 | 1 | 2 | 3 | Total |
|---|---|---:|---:|---:|---:|---:|
| empty | $1$ | 0 | 0 | 3 | $-3$ | 0 |
| $(1)$ | $(q+q^2+q^3)V$ | 1 | $-4$ | 4 | 0 | 1 |
| $(2)$ | $q^2 S_{(2)}V+q^3 V^2$ | 2 | $-1$ | 0 | 0 | 1 |
| $(1,1)$ | $q^2 A+q^3 V^2$ | 1 | $-2$ | 0 | 0 | $-1$ |
| $(2,1)$ | $q^3 S_{(2,1)}V$ | 2 | 0 | 0 | 0 | 2 |
| $(1,1,1)$ | $q^3 S_{(1,1,1)}V$ | 1 | 0 | 0 | 0 | 1 |

Here $\Lambda^2 A$ has shape $(2,1,1)$ and $\Lambda^3 A$ has shapes $(3,1,1,1),(2,2,2)$. These follow by expanding the elementary symmetric functions on pairwise products of distinct defining variables. The squares of $V,A$ follow by the vertical strip rule. For each resulting shape $\gamma$ multiplying $S_\mu V$, count the Littlewood–Richardson tableaux of $\eta/\mu$ with content $\gamma$ over all even-row $\eta$ of at most $n$ rows. Each such $\eta$ contributes one $O(n)$ singlet by the orthogonal invariant theorem. [edge.py](edge.py) fills the tableaux directly. For example in the third row the $V^2$ term can fill either a new row or two boxes on the first row. With $S_{(2)}V\otimes A$ only a single contribution remains, of negative sign.

The same finite tableau problem works for **all $m\ge3$**. The added size $|\gamma|$ is at most $k+2(3-k)=6-k$. First complete the $b$ rows of length one. The number of rows which can end with length at least four is at most
$$
 \frac{6-k-b}{2}=3-b-c\le m-b-c .
$$
Thus all boxes in columns three and higher are on the top rows which were already of length two. The lower part uses columns one and two, on the $b$ rows and at most $n-\ell(\mu)=2+c$ new rows, with $\ell$ denoting row count. The parts share no row or column. Increasing $m$ just adds an empty skew row between them. The tableau coefficients are unchanged. The required number is $0+1+1-1+2+1=4$.

## The three current probes

Use the three determinant coefficients of [the neutral top calculation](SPIN.md#the-neutral-top) in order $(3),(2,1),(1,1,1)$. For each row of probes take the opposite diagonal currents in all $m$ flavour directions, with positive mode number one plus the corresponding part of the row partition padded by zeros. The probe matrix is entirely in the vacuum current sector, so the [symplectic boson realization](../tower/OPE.md#pairing-the-determinant) at the same level computes its entries using the affine brackets.

Let $\pi$ be the permutation in a determinant term and let $b_i$ be the assigned probe derivative orders. Each diagonal probe pairs two opposite quarks with the two slots carrying its flavour. In each permutation cycle these pairings require one common colour. There are two Wick placements per probe. Distribute the opposite quark orders as $r_i,b_i-r_i$ with $0\le r_i\le b_i$. The divided derivative order in determinant row $i$ is
$$
 r_i+b_{\pi(i)}-r_{\pi(i)} .
$$
Sorting the nonzero orders selects the column. Each assignment has weight $2^m\operatorname{sgn}(\pi)n^{\#\mathrm{cycles}(\pi)}$.

Before the order restriction the sum over permutations for one assignment is $2^m n!/2$, by the falling factorial on $m=n-2$ positions. In units of this number a fixed arrow $i\mapsto i$ has weight $n/3$. Any specified $i\mapsto j\ne i$ has weight $-1/3$. For the first, remove one cycle. For the second, collapse the arrow and change the permutation sign. In both cases the remaining falling factorial ends one position earlier.

* For $(3)$ the two extreme splits always give column one. Each of the two interior splits gives column one on a loop and column two otherwise.
* For $(2,1)$ a triple collision uses one specified off-diagonal arrow in either of two splits. Three separate ones require splitting the two derivatives evenly and avoiding a loop and one off-diagonal arrow with the same head or tail. Thus the first and last entries are $-2/3$ and $2(4-n)/3$. The row sums to six.
* For $(1,1,1)$ there is no triple collision. For six mixed splits two disjoint alternatives for a collision each have weight $-1/3$. The row sums to eight.

This gives the [displayed matrix](SPIN.md#the-neutral-top). [probes.py](probes.py) enumerates permutations and derivative assignments at $5\le n\le8$ and checks the closed determinant. It also tests the coefficient for generating the next top through 100 occupied orders.

## Reproduction

Run `python3 -B verify.py` from this directory with the [verifier](verify.py). The [manifest](inputs.sha256) includes the shared flavour routine and the four local Python files. Only the Python standard library is needed for these checks. The all-rank current and representation arguments are separate from the [finite computations](receipt.txt).
