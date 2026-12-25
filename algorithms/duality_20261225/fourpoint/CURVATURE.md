# Which clusters can contribute to the mass derivative?

[Contour prescription](CHAMBERS.md) · [Six-variable result](SIX.md) · [Exact moments](moments.py)

Set $e=t,\ \mu=s t$ with indeterminate slope $s$. Count the power of $t$ in $Z_k$ before dividing by $b=e^2-\mu^2$. Each integration coordinate contributes three, two from the prefactor and one from the volume element. The extra fixed weight in odd type $C$ contributes two. At limiting separations $0,1,2$ up to sign, the interaction $V$ has orders $6,-4,1$ respectively. At all other separations it has order zero. The orders of $F$ at fixed centres are

| Family | $0$ | $\pm1/2$ | $\pm1$ |
|---|---:|---:|---:|
| $B,C$ | 4 | $-2$ | 0 |
| $D$ | 2 | $-2$ | 1 |

For a moving group write the limiting positions as $u+j$ for one colour $u$ after choice of signs. The characteristic factors have order two at $j=0$ and order $-1$ at $j=\pm1$. These orders refer to the rescaled rational integrand, before taking its local residues. Thus they bound the order of the summed residues from below. In particular the common power is unchanged by a derivative at a repeated pole in the rescaled coordinates.

## Squares of second differences

Let $n_j$ count the positions on a unit lattice and $c_j=2n_j-n_{j-1}-n_{j+1}$. All sums below run over the specified lattice, and the occupancies have finite support. The second difference squared has diagonal entry six and off-diagonal entries $-4,1$ at displacements one and two.

* For a moving colour use the integer offsets from $u$. Its order is
  $$
  \frac12\sum_{j\in\mathbb Z}c_j^2+c_0
  =\frac12\left(\sum_{j\in\mathbb Z}(c_j+\delta_{j0})^2-1\right).
  $$
* For the fixed half-integers count each coordinate and its negative. Their order is
  $$
  \frac14\sum_{j\in\mathbb Z+1/2} c_j^2 .
  $$
* For the fixed integers again count both signs, including twice each zero, and add $\nu$ at zero. Their order is
  $$
  \frac14\left(\sum_{j\in\mathbb Z} c_j^2+\sigma c_0\right),
  \qquad \sigma=1\text{ for }B,C,\quad \sigma=-1\text{ for }D .
  $$

For example the interaction between a position and its own reflected copy contributes half of the interaction order at twice that position. At a half-integer this accounts for $-2$ at $1/2$. For integers the correction $\sigma c_0/4$ adds $\sigma$ at zero and $-\sigma/2$ at one. Combined with the reflected copy this gives the two rows of the table. The odd weight alone has order two, and its cross terms give $V(x_i)$. Fixed integers and fixed half-integers have no singular cross terms.

For a nonempty moving group the sum of $c_j+\delta_{j0}$ is one and its first moment is zero. Squared norm one would require just $\delta_{j0}$, impossible for a nonempty finite configuration. Norm squared three requires two $+1$ entries at $p,q$ and a $-1$ at $p+q$. The second moment is both $-2pq$ and $-2K$ for $K$ moving variables. Hence the two offsets have the same sign. With positive sign the unique solution counts the diagonals $i+j+1$ of a rectangle, $0\le i<p,\ 0\le j<q$. When $p=q$ the coincident entries give norm squared five and the order is two.

For a nonempty half-integer group the positive half has zero sum of $c_j$ and is nonzero. Order one requires $+1,-1$ at $0<a<b$ on that half, and $b^2-a^2=2K$. For the integer group put $c_0=2t_0$. The positive half sums to $-t_0$. Its squared norm is at least $|t_0|$, so the order is at least $t_0^2$. For $t_0=0$ a nonempty group has order at least one, with the same two-entry pattern at equality and $b^2-a^2=2K+\nu$. For $|t_0|=1$ equality requires $\sigma t_0=-1$ and one positive-side entry $-t_0$. The outermost nonzero second difference is negative, forcing $t_0=1$ and type $D$. These bounds use no cutoff on the number of variables.

## Two orders suffice

Every nonempty group has order at least one. For two groups to contribute at order two they must each have order one and only the constant Taylor coefficient of their mutual regular interactions can enter. Their leading moments then factor by [the chamber argument](CHAMBERS.md). Each order-one zeroth moment vanishes in the [calculation](moments.txt). This also follows by reversing both $e$ and $\mu$ in that group after the specialization with the four pole labels: it exchanges the two labels in each pair. The residue sum for the fixed limiting profile is even, while the candidate term has odd degree. The fixed integer and half-integer passes can equally be kept together, as in the implementation. In odd $C$ a group with a moving label can only occur together with a nonempty fixed group including the extra zero weight. This explains why the odd answer has no moving term.

For the one remaining group divide by $b/2$. At order two only the value of the regular product at the centre is needed. At order one the potential $t^{-1}$ coefficient cancels. The finite term uses its first derivatives with respect to the centre coordinates. Explicit first derivatives of the remaining regular factors in the parameters vanish in the paired product, or multiply the zero leading moment.

For clarity, the [moment output](moments.txt) uses twice the limiting positions, or twice the offsets for a moving group. After the profile, the first entry is the coefficient multiplying the regular product. Subsequent entries are the coefficients multiplying its partial derivatives, with equal positions combined at their first occurrence. The regular product is the original product of linear factors at the limiting arguments, dropping each individual zero factor before evaluating. In particular, one must keep the **other** factor of a quadratic if it is nonzero. For $K=6$ the positive moving profiles give

| Twice the offsets | Value and first derivatives |
|---|---|
| $(2,4,6,8,10,12)$ | $(0,0,64,128,192,256,320)$ |
| $(2,4,4,6,6,8)$ | $(0,0,0,0,-128,0,-64)$ |

The local Taylor calculation uses the same chamber functional as for the equal-rotation proof. All surviving nonpointed vertices have surplus zero. At pointed vertices the required surplus is at most two. Each unvanishing small linear factor after taking out $t$ is linear in $s$. [moments.py](moments.py) stores the signed multiplicities of these factors, forms a common polynomial denominator over the rationals, and verifies exact divisibility and a constant quotient for every moment, including all vanishing profiles.

Finally, the equal-rotation calculation excludes a factor $e$ from the reduced denominator at generic $\mu$. All possible poles of the contour sum are affine hyperplanes because basis solutions are linear in the labels. Near the origin any remaining singular factor through the origin has nonzero $\mu$ coefficient. In the chart $e=z\mu$ it becomes $\mu$ times a unit at $z=0$. Hence each homogeneous coefficient computed at generic slope continues to $z=0$. The absence of orders below two and the constant quotient after division by $b/2$ give precisely the physical second mass derivative at $e=0$. No interchange of two singular termwise limits is required.
