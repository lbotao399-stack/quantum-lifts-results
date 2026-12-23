# Testing division on the finite trace identities

The reference revision is [5c578e5](https://github.com/lbotao399-stack/quantum-lifts-results/tree/5c578e52d3b96dd3643726ded406dde1f2068607). Use the [version 2 criteria](../../research-roadmap/README.md#t1) and the same relative theory. The through-30 comparison at rank three, including its preliminary orthogonal side, is a known input.

## A test without expanding the final product matrix

Use the complete universal complex of traces at the given loop value and its ideal of finite identities. Enlarge the ideal in the **domain** of the differential by saturating its sum with universal boundaries. Keep the original ideal in the **target**. Test whether the positive orders one and two of this restricted differential count exactly the extra independent product directions after removing state torsion. Check the entire incoming space, nonunique lifts, and a possible second coefficient already generated at order zero or one. Compare with direct reduction in small complete complexes with and without incoming torsion. Then apply the criterion to the known symplectic simple and orthogonal double zeros.

## A new test on physical charges

For $SO(2r+1)$ and $Sp(r)=USp(2r)$ take energy $E=2r+5$, left and right magnetic spins $J_L=1$, $J_R=0$, and internal **weights** $(R_1,R_2,R_3)=(2r-2,3,2)$. Test rank six first, at level $j=2(E+J_L)=36$. Include all compact summands and all adjacent spaces, with no projection to a single flavour highest weight or to right spin zero. In flavour-first order the four middle slots are
$$
(2r-1-s,4-s,3-s;s,s)_{2r+4-s},\qquad 0\le s\le3,
$$
where $s$ counts each dot and the subscript counts letters. The [known compact family](../so_sp_product_map_20261221/README.md) contributes one weight here. It does not compute the block. Separate it and report the independent remaining multiplicities. Predict one simple symplectic division in the full block, no orthogonal division and no residual quotient after division on either side. Determine all losses in the other summands and check them independently. Test the same claim for unbounded rank. Preserve any exceptions.

## A higher charge

Separately test the highest flavour and right singlet at $E=2r+7$, $J_L=1$, $(R_1,R_2,R_3)=(2r+1,2,2)$. At rank five this has $j=36$ and undotted type $(12,3,3)$ at length 16. The [lower-rank rows](../so9_sp4_marked_20261221/data/gains.csv) suggest one simple zero on **each** side and vanishing quotient after division. Check that the new gain survives multiplication by the quadratic scalar. Multiplication can vanish even on a nonzero class.
