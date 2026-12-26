# One string per selected node

[General charge formula](STRINGS.md) · [Jacobi argument](JACOBI.md) · [Tests](strings.txt)

Let $S$ be a nonempty subset of simple nodes, let $\gamma$ be their root sum and let $k$ be their number. Count the edges of the induced Dynkin graph, counting a multiple bond as **one edge**. Write $n_i$ for the long squared length over the squared length of the simple root at $i$.

At the sum mass $\epsilon_+$ the derivative is zero unless $S$ is connected. For connected $S$ it equals $K(E,F;n\tau)$ with $n=\max_{i\in S} n_i$.

At the difference mass $\epsilon_-$ the complete rule is

| Edges | $\left.\partial_\mu\mathbb E_\gamma\right|_{\epsilon_-}$ |
|---|---|
| None | $(-1)^k\displaystyle\sum_{i\in S}\big[J(E;n_i\tau)-J(F;n_i\tau)\big]$ |
| One, joining $i,j$ | $(-1)^{k-1}K(-E,F;\min(n_i,n_j)\tau)$ |
| At least two | $0$ |

In the last row the value also vanishes, so there is at least a double mass zero whenever the trace is holomorphic in the mass.

## Proof

The sum of a nonempty connected subset is a root. Grow it one adjacent node at a time and use the root string through the previous root with negative pairing. A positive root cannot have disconnected support. The squared length of the sum is the shortest squared length in the subset. Indeed each edge subtracts the larger of the two endpoint squared lengths from the sum of squared lengths. There is at most one bond joining unequal lengths. This proves the sum-mass rule by (37).

The same norm calculation for $\rho-\gamma$ gives
$$
 |\rho-\gamma|^2-|\rho|^2
 =-\sum_{\substack{\{i,j\}\text{ edges}\\\text{induced on }S}}
       \max(|\alpha_i|^2,|\alpha_j|^2).
$$
In particular $\rho-\gamma$ is in the orbit exactly for an independent set, when the commuting simple reflections at its nodes produce it. This proves the first row by (39).

A decomposition in (38) must have $m=1$. It removes an independent set $A$ from $S$ with sign $(-1)^{|A|}$, leaving a connected nonempty set $T$ for the root. With at least one edge, all other components must be isolated. Remove those isolated nodes first. In the remaining tree of size two the possibilities remove neither endpoint or exactly one. On a mixed bond the whole root has short length, so its term cancels the short singleton. On an equal bond either singleton cancels it. This leaves the negative of the term from a longest singleton. Its first argument is $-E$ by the norm calculation. Reinserting the isolated signs gives the second row.

For a tree of at least three nodes, the allowed $A$ within that tree are exactly the subsets of its leaves. Indeed a removed internal node would have two retained neighbors which cannot be reconnected. Conversely at least one internal node remains after deleting any subset of leaves. Choose a leaf whose deletion cannot change the shortest length of $T$. If an internal node is short, any leaf works. If all internal nodes are long there is at most one short leaf, so choose a long leaf. In the equal-length case there is no restriction. Toggling the chosen leaf preserves the length and the first argument of $K$ by the norm calculation. It reverses the sign. This proves the vanishing.

## Published twisted genera

Use [Duan, Lee, Nahmgoong and Wang, (4.10), (A.11), Tables 9–12](https://arxiv.org/abs/2103.06044). In additive variables the theta addition identity converts the antisymmetric combination of the index-one generators $A,B$ into the product of the two odd thetas at the sum and difference. More precisely,
$$
 \frac{A(x)B(y)-A(y)B(x)}{12}
 =\theta_1(x+y)\theta_1(x-y)/\eta^6
$$
with $A=\theta_1^2/\eta^6$, using the same argument convention for every function. Both sides have the same multipliers in $x$, agree at $x=0$ and have the same zeros at $\pm y$. The phase of $\theta_1/\eta^3$ cancels within each ratio. Use
$$
 \frac{\vartheta(\mu+\epsilon_\pm;n\tau)
       \vartheta(\mu-\epsilon_\pm;n\tau)}
      {\vartheta(E;n\tau)\vartheta(F;n\tau)}
$$
for a factor labeled by sign and nome multiplier $n$. The plus factor at $\epsilon_-$ is $-1$, and the minus factor at $\epsilon_+$ is $1$.

* The two simple $G_2$ charges give the plus factor at $n=1,3$ respectively for the long and short nodes. Differentiation gives (37) and the first row above.
* For $G_2$ at $(1,1)$ the product is minus at $n=1$ times plus at $n=3$. It gives $K(E,F;3\tau)$ and $-K(-E,F;\tau)$, so the two derivatives use **different** nomes at the same electric charge.
* At $(1,1,1,1)$ in $F_4$ the factors are plus at $2$, minus at $2$, and two minus factors at $1$. The derivatives are $K(E,F;2\tau)$ and zero. The printed product gives a triple mass zero at $\epsilon_-$.
* The $(1,1,1)$ rows for $B_3$ and $(C_3)_0$ contain two minus zeros at $\epsilon_-$. Their derivatives there vanish. The last hatted factor of the first $B_3$ row as printed has two $A$'s in the subtracted term. No plus-mass check uses that factor.

## Reproduction

With Python 3.11 or later, SymPy and python-flint run

~~~sh
set -eo pipefail
python3 -Bu strings.py | diff -u strings.txt -
~~~

[The program](strings.py) enumerates the truncated denominator by multiplication, checks the norm and inversion identities, and tests all 715 nonempty subsets in the nine diagrams listed. For general charges it multiplies the theta products as truncated series. Independently it expands the charged logarithmic derivative using [the signed root product](circle.py), adds the perturbative terms and multiplies by the mass value. It compares both rotations at two finite-field points. The comparison includes the zero electric charge and every order from zero to the indicated instanton cutoff. The support counts in the output count nonempty sums after combining identical terms. The proof above concerns the full series.
