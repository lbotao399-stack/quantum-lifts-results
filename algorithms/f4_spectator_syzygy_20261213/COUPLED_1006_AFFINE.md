# Fixed-output 1006: actual affine coupling, 2026-12-16

The first complete differentiated-scalar fixed output with its two already
accepted incident matter blocks has been solved over Q, not just ranked.

Use the independently authenticated complete literal row packet for output
1006 (569 generator equations equivalent to 2163 original equations,
1117 native paired scalar/ghost coordinates), and the accepted paired
matter bridges of 0008 and 2006. No coordinate or ghost copy is deleted.
For each of these matter blocks write its complete affine family as
x_block = H z + P v, with every column of H retained and v consisting of
the prescribed common scale and both old homogeneous parameters. The
two blocks contribute respectively 2 and 5 equalities and 1 and 2 local
homogeneous parameters. The other eight incident types retain all their
native coordinates without yet imposing their unsolved matter equations.

The resulting matrix has 576 rows and 1120 new/auxiliary columns, plus
three old parameter columns. The rank upper bound is 153+7=160, using
the previously certified exact rank of the full differentiated-scalar
output and seven appended equations. Exact modular elimination at
1000003, 1000033 and 1048571 attains 160. The selected literal square
minor is also checked nonzero over Q. Solve for each of the three old
parameter basis vectors using this minor, then test the complete
original-coordinate rational residual (Python Fraction independently
of FLINT's solve).

Results from the successful run:
- rank 160, attained at every tested prime;
- exact old compatibility rank 0 (all three old directions admissible);
- 1728 exact original generator/parameterization row residual checks,
  all zero;
- fixed-old homogeneous dimension 1120-160=960 (the auxiliary
  homogeneous parameters are uniquely determined by the corresponding
  native blocks, because the bridge columns are independent).

The three particular witnesses do not replace the 960-dimensional
homogeneous solution space. All native equations and freedoms are kept
for subsequent coupling. In particular this establishes feasibility of
this restricted set of equations only, not global augmented membership.
The remaining eight matter types of this output, all other outputs and
both composed compatibility directions still have to be included in
the global solve. Failure of an arbitrarily chosen particular witness
at another output is not an obstruction.

Implementation: [coupled_1006_affine.py](coupled_1006_affine.py).
[Successful exact workflow](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49863093334)
at commit 0205dce9bbedca645ef54913ccbba86dae64773b.
[Full rational witness artifact](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49863093334/artifacts/17029909123),
ZIP SHA256 35a77cb08cb931c7b46bf9a31ecb420640c29d9944515b77c665e954be091d52.
The first workflow 49862932599 failed before any native calculation
because of a transcribed gzip digest; the corrected workflow checked
the original independent digest without weakening authentication.

Canonical main remains 76/100. No gate credit, no projection, no
additional SU3 calculation, and no fourth-order conclusion.
