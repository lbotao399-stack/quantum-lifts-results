# Complete wide-target method

The [five remaining routed degree-fourteen source orbits](../su3_ward_next_20261213/RESULTS.md) can reach only
the degree-twelve target diagrams `(7,5)`, `(6,6)`, and `(6,5,1)`, after the
two inherited width-three closed-source maps are accounted for. The
ordinary rotation highest weight `(6,5,1,0,0)` contains these three target
diagrams, each once. This single weight therefore detects every copy of
each remaining target module. It is an auxiliary native weight at
physical level 35, used to test the complete Taylor modules; it does not
extend the registered physical-level census.

The complete cochain dimensions at lengths one through twelve are

`0, 2, 44, 488, 2166, 5292, 7379, 6006, 2832, 744, 98, 6`.

`dimension_audit.py` independently reproduces all seventy-two separate
diagram/length/parity entries. Its Schur character calculation expands
the Jacobi--Trudi determinant into assignments of labelled permutation
cycles to bins of specified degree. Its equivariant onto-map calculation
tracks the number of occupied target cycles of each length. These are
separate implementations from the inherited Murnaghan--Nakayama
character calculation and subset inclusion-exclusion onto-map count.
Adding one box to the even rotation diagram `(6,5)` gives exactly the
three displayed Taylor diagrams. The complete invariant colour traces
include the traceless subtraction and both charge-conjugation parities.

## Rational zero-kernel certificate

Use the repository's classical differential `Q0` and Cartan restriction
`rho_C`. At each length, form the complete joint map with components
`Q0` and `rho_C`, with both conjugation parities and every native
finite-colour relation included. Classical incoming boundaries lie in
the kernel of that joint map. Consequently

```
dimension of ker(rho_C on classical cohomology)
 = complete middle cochain dimension
   - rank(incoming Q0)
   - rank(joint outgoing Q0 and rho_C).
```

A nonzero minor modulo a prime proves a lower bound on the corresponding
rational rank. If the two minor orders sum to the independently certified
middle dimension, the rational kernel is zero. This conclusion uses no
claim that a modular zero must be a rational zero. The recorded ordinary
outgoing ranks are also lower bounds; an unsaturated cohomology bound
alone does not determine an exact positive rational cohomology dimension.

The input matrices and the native finite-colour coordinate construction
are the immutable eleven source files listed in `CARTAN_REGISTRATION.json`.
The filename of the historical driver does not choose the gauge group:
the command explicitly passes `SU3`. Every attempt has a fixed seed and
retains its output, exit status, timings and hashes. The resource limits
are prospective. Incomplete attempts are retained. A finalized, hashed
checkpoint containing a nonzero native minor can certify its rank lower
bound, even when later rows were not evaluated. A changing live checkpoint
is excluded from the combined proof. A timeout without a selected minor
does not certify a map rank. `cumulative_peak_rss_kib` is the maximum of all previously
completed children, including compilation, rather than a separate peak
measurement of one mathematical solve.

Complete explicit cocycles give a second exact route to the joint bound.
The rank of the joint outgoing map equals the outgoing classical rank plus
the rank of Cartan restricted to the classical kernel. Consequently, if
complete closed representatives have independent Cartan images, their
number adds to any witnessed outgoing-rank lower bound. This keeps the
complete native domain and needs no additional native Cartan row sweep.
The registered literal calculations currently give independent counts
`2,19,8,6` at lengths `5,6,7,8`, respectively. Their exact integer Cartan
determinants are `-663552`, `-84495767949234467194240606666752`,
`369768517790072832`, and `8358844170240`. The length-seven certificate
retains the inherited primitive's full finite-colour residual identities;
it does not claim their unreduced free-trace polynomials vanish.

The aggregation script authenticates the complete coefficient receipts,
reconstructs each selected Cartan matrix from its saved polynomials, and
recomputes its integer determinant over the rationals. The two closed
classes fix length-five cohomology exactly at two, and the nineteen closed
classes fix length-six cohomology exactly at nineteen. Length seven is
also complete at both registered primes: the incoming rank `3551`, outgoing
rank `3820` and eight independent closed Cartan images give
`7379-3551-3820=8` and zero Cartan kernel. The finalized length-eight
outgoing lower bound is `2174`; a witnessed rank `2180` would settle both
length eight and length nine. The separately registered selected-column
calculations retain the full `6006`-coordinate source and are described in
[MINOR_COLUMNS.md](MINOR_COLUMNS.md).

## Consequence for the full second page

Cartan restriction respects the classical Taylor-module decomposition.
If one of the three diagrams had a nonzero kernel in any multiplicity
copy, its ordinary rotation highest-weight component would also have a
kernel at `(6,5,1,0,0)`. Zero kernel there therefore establishes zero kernel
on the entire corresponding modules at that letter length.

The [inherited pagewise restriction theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md) says every incoming
perturbative image has zero Cartan restriction. A Cartan-injective target
cannot be reduced by an incoming first-page image; its later page is a
subspace with the same injectivity. The complete reverse-Ward identities
then confine the second-page image to the five compatible diagram pairs.
For the three pairs considered here, a saturated joint-map certificate
annihilates the second image at the certified length. All earlier images,
all first corrections and every homogeneous first correction remain.

The [twelve-slot Ward certificate](../su3_ward_next_20261213/RESULTS.md) suffices at target lengths at least four.
The actual remaining source orbits have no source lengths below four,
and their only possible length-four classical kernels were already proved
zero in the preceding packet. Thus no unproved thirteen-slot identity is
needed for the remaining routed maps. Auxiliary target lengths one through
three are retained as full-module controls.

This calculation earns no score for a negative second-differential answer.
An unfinished length set does not decide an entire remaining orbit. It
does not assert a physical operator, instanton or chaos result.

## Exact long-length Cartan support

At the auxiliary weight `(6,5,1,0,0)`, every monomial has one even scalar
Taylor coefficient and `Y-1` odd ghost Taylor coefficients. A ghost has at
least one dotted derivative, and the total dotted degree is eleven.
Consequently at least `2(Y-1)-11=2Y-13` of the ghost factors must have
exactly one dotted derivative: assigning two derivatives to every other
ghost already uses the entire available dotted degree. Any dotted
derivatives on the scalar strengthen this bound.

The rank-two Cartan has four independent odd first-derivative ghost
coordinates, one for each of the two Cartan directions and each of the
two dotted directions. Any product requiring at least five of them is
zero in the exterior algebra. Hence Cartan restriction is identically
zero on the entire native cochain space at `Y>=9`, before taking
cohomology. This preserves every trace relation and both parities.

Thus the joint rank at these lengths equals the outgoing classical rank.
For example, the original completed length-eleven and twelve minors give
the exact ranks `92` and `6` on the last two nonzero edges. The preceding
rank `652` is now independently certified at both registered primes, so
length ten is settled by the complete equality `744-652-92=0`. Length nine
still depends on its incoming edge from length eight. It is unnecessary
to regenerate an already certified tail edge merely to append identically
zero Cartan rows.

## Reproduction

From the repository root:

```sh
python -B algorithms/su3_remaining_orbits_20261213/dimension_audit.py \
  --verify algorithms/su3_remaining_orbits_20261213/dimension_receipt.json
python -B algorithms/su3_remaining_orbits_20261213/cartan_pass.py \
  --repository /path/to/public-native-checkout \
  --output /path/to/fresh-native-output --prime 1000003
```

The independently written streamed native calculation is a separate
method and must preserve its own registration, executed source and
receipts. Agreement with a saved first-prime summary is not a substitute
for recomputing the decisive maps.
