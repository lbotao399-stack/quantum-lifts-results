# Why one class escapes the stable restriction

[Rank proof](RANKS.md) · [Rational restriction](restriction.py) · [Mixed substitutions](mixed.cpp)

Write $I$ for the kernel of stable trace specialization at nine colours. Work dually on $H(I)^*$ with the [opened paths, closed hooks and shifts](../so11_window_20261220/OPERATIONS.md). Restriction from the stable dual is marking ten edges. At scalar tops this already spans every even-length class by the scalar minors. The slot substitution $\rho$ replaces a selected single slot by an exterior pair, with the odd Leibniz sign. It commutes with marking. It therefore carries restricted classes to restricted classes.

## The rational codimension

At Taylor diagram $(5,4,2,2,2)$ and length 14 the open calculation leaves nine coordinates with one odd end and five with a closed hook of excess one. In the unprojected equations there are 525 variables and five hook inputs. Removing 84 gauge directions leaves rank 432 on 973 rows. All free columns reconstruct over the rationals and solve the original equations. Thus

$$
525+5-84-432=14.
$$

To prove an **upper** bound on the restriction rank, generate every stable dual of this length and Taylor degree. There is precisely one positive hook, of shape $(k,1)$ for even $k$. The other factors are scalar. Polarize the individual slots of the product of scalar traces, using distinct labels. Apply $\rho$ with a functional selecting one of the labels in the chosen length-$k$ factor. The result is the exterior pair in that circle. These span its hook by the [one-pair calculation](../so11_window_20261220/OPERATIONS.md#one-exterior-pair). Taking the desired Taylor type commutes with passing to this span. In Young coordinates remove a vertical pair from the desired diagram and add one box in every allowed position. This is exactly `sources` in [restriction.py](restriction.py). The resulting shapes have degree 14 and lie in the scalar window. Conversely every such operation on a scalar restriction is a restriction. It suffices to use the **entire** scalar solution spaces at those shapes since the scalar restriction ranks saturate them.

After applying the operation to those solutions there are 17 columns. Keep the closed coefficients on exterior pairs. They are independent as hook coordinates in this diagram because the five overcomplete inputs have true dimension five. In the open rows append all $\delta P-U L$ columns for a boundary $\delta P$ and the shift $U L$. The kernel dimensions for the 82 boundary and shift parameters alone, the combined 99 parameters, and the closed rows alone are respectively $0,4,94$. Consequently

$$
\begin{aligned}
\operatorname{rank}(\text{restriction})&=(99-4)-(82-0)=13,\\
\operatorname{rank}(\text{closed projection})&=99-94=5,\\
\operatorname{rank}(\text{open part on its kernel})&=13-5=8 .
\end{aligned}
$$

The rational calculation substitutes the 17 columns into the traceless shift equations and the full cut equations, allowing every coefficient on the right in $U B$. The independent modular sections compute $(8,5)$ at both primes. This leaves one dimension at length 14 in the kernel of the primal map from $H(I)$ to stable cohomology.

## The mixed action

At degree 16 the one-hook ranks on $(4,4,4,2,1,1)$, $(5,5,4,2)$ and $(5,4,4,2,1)$ are short by one each when only zero-hook inputs are used. At length 13 the analogous projection must be taken jointly with excess two. Here are the additional columns.

Take a length-preserving substitution on a one-hook lift with closed factor $(2,1)$. Write $[A|B]$ for a cyclic word of two exterior packets $A,B$. If $v,w,x,y$ are degree-one Taylor slots, the cyclic join of $[v|w|x\wedge y]$ gives the boundary relation

$$
[v\wedge w|x\wedge y]
=[w|v\wedge x\wedge y]-[v|w\wedge x\wedge y].
$$

Thus substituting $x\wedge y$ for the first slot of $[u|v\wedge w]$ uses the right side with an overall minus sign. The two other substitutions give $[u|x\wedge y\wedge w]$ and $-[u|v\wedge x\wedge y]$. Project the sum with the prescribed slot functional to $(2,1,1)$. Moving through the preceding open factor contributes $(-1)^p$ for its $p$ odd ends. Passing from this join relation to a total boundary only changes the purely open part, since a cut opens the circle. The same applies to the corrections to the representative of the circle.

In [mixed.cpp](mixed.cpp), `one` takes the kernel of the first drop and subtracts its boundary by the stored section. It tests closure on both pieces. `onhook` applies the three displayed substitutions. `onopen` moves the selected slot through all three hook slots and then moves the replacement pair back, with adjacent Young exchanges. It uses the [corrected open action](../so11_window_20261220/OPERATIONS.md#one-exterior-pair). The zero-hook term of the input contributes the ordinary scalar derivatives to the one-hook projection. At length 13 the open coefficient of a $(2,1)$ hook has length eleven, too short to carry an extra scalar spectator. At 14 restrict that coefficient to have no such spectator. This avoids generating a second positive hook in these columns. The omitted inputs are unnecessary for a lower bound. In both cases the single closed factor of excess two has cut dropping two, so eliminating its open boundary changes only the zero-hook projection. The code checks the preserving cycle condition separately on each retained projection.

At length 13 the ranks on the two projections jointly are 103 and 222 at degrees 15 and 16. They equal the sums of the surviving dimensions after subtracting the first-drop ranks. At length 14 subtract the rank on the excess-two projection from the joint rank to get the rank at excess one on its kernel.

| Diagram | Excess-one coordinates before the drop | Drop rank | From zero hooks | Joint rank minus excess-two rank |
|---|---:|---:|---:|---:|
| $(4,4,4,2,1,1)$ | 8 | 0 | 7 | $10-2=8$ |
| $(5,5,4,2)$ | 26 | 0 | 25 | $28-2=26$ |
| $(5,4,4,2,1)$ | 35 | 1 | 33 | $37-3=34$ |

None of these three targets can be obtained from $(5,4,2,2,2)$ by removing one slot and inserting a vertical pair. Every input is therefore a restriction. This fills the three missing coordinates.

## Descendants

The one-dimensional primal kernel at degree 15 is killed by lowering since the lower-degree kernels vanish. The [translation commutator](../su_windows_20261220/PROOF.md#taylor-lowering) has no kernel on a nonrow initial type. At degree 16 it forces one copy in each allowed extension

$$
(6,4,2,2,2),\quad (5,5,2,2,2),\quad (5,4,3,2,2).
$$

To get the opposite bound, omit the **entire** exceptional parent at degree 15 from the rank test. The code recomputes all ten reachable targets at both primes. The three displayed zero-hook ranks fall from $(14,13,17)$ to $(13,12,16)$, with unchanged one-hook ranks $(31,12,25)$. The seven other joint ranks are unchanged. The higher hooks already come from stable restrictions by the marking argument. Hence the forced three copies exhaust the new kernel. The long exact sequence gives their odd length-13 classes.
