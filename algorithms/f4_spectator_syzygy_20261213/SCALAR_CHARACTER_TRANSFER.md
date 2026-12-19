# Complete character bound for literal scalar transfer (2026-12-15)

Canonical main remains 76/100. This checkpoint claims no new gate.

## Exact scalar-transfer rank, independent of the native coefficient generator

Let V be the 52-dimensional adjoint, and write e_j for the character of its jth exterior power. The two-column spectator already satisfies the first adjacent exterior transfer, hence has character s_(222)=e_3^2-e_2 e_4. On three columns with weight (3,3,3), the two adjacent column raising operators have zero Cartan weight. In any finite-dimensional characteristic-zero sl2 module, a weight-zero vector killed by the raising operator is killed by its lowering operator as well (each nontrivial even highest-weight summand has nonzero raising on weight zero). Consequently the intersection of these two literal kernels is precisely the sl3-invariant subspace at that column weight. The exterior Cauchy identity identifies this space with S_(333)V, the multiplicity space of the column det^3 representation. This is a kernel identity, not the application of a projector.

The dual Jacobi–Trudi determinant gives
s_(333)=e_3^3-2e_2 e_3 e_4+e_1 e_4^2+e_2^2 e_5-e_1 e_3 e_5.
The remaining transfer on S_(222)V tensor exterior^3 V therefore has exact rank, in each highest multiplicity space, equal to the multiplicity of that type in the domain minus its multiplicity in S_(333)V. All literal source columns are retained.

Independent root enumeration and Weyl alternation in full_scalar_character_control.js reproduce all 190 existing raw and final multiplicities in the original plan. The independently executed full-scalar-character-control.json records:
- spectator: dimension 129428650, 53 types, 202 copies;
- full raw three-column domain: dimension 2860373165000, 211 types, 159798 copies;
- full scalar kernel: dimension 321034823460, 190 types, 16151 copies;
- the 21 additional raw types have zero kernel (61 raw copies), explaining 159798-159737=61;
- 97 ghost-active types: 126002 raw highest columns and 12892 final scalar copies; after retaining every ghost multiplicity, 294994 raw and 30112 final paired variables.

The new literal_scalar_transfer.cpp evaluates the original remaining-transfer rows by all inverse exterior preimages. It stops only at a minor saturating the independently proved exact characteristic-zero rank. Thus a saturated selection of original rows spans the entire original row space; the exact rational kernel of those rows is the full transfer kernel. A deficient selection proves nothing. The replay uses explicit forward deletion/insertion signs but shares the inherited highest-coordinate recurrence; its archived control is essential. No native coefficient production is claimed complete from the character calculation alone. This is a separate nonbenchmark computation, not a measured speedup.

Five as-yet missing types in the ten-type continuation (1014,1015,1104,2004,2006) are scheduled in [run 49510859144](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49510859144). The workflow first replays the independent character calculation and archived 0008 literal rows, then computes rational kernels and replays every selected literal row. The five earlier verified types remain untouched.

## Native raw output packets

2011 was assembled and authenticated in [49489833402](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49489833402). The corrected independent combiner in [49509650328](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49509650328) authenticated the original ZIPs and completed 0112 and 1102 without repeating their solves. These three complete outputs cover 379688 original equations, 128696 selected equations and 228562160 exact reconstruction comparisons. This brings the complete producer packet inventory to 69 of 72; full mixed archive validation is still required. The remaining outputs are 0111, 1021, 1111. The original 0111 shard 3 was cancelled without usable output; [49509460187](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49509460187) is its isolated recovery. The earlier 1021 shard 2 was also cancelled. No completed whole packet is rerun.

The full augmented matter/scalar membership test remains open, with both compatibility rows and both homogeneous dual directions mandatory. No new SU3 scan: PR22 already decided the full registered level-29 charge chain and all 21 routed rotation orbits through level 30 as zero. No scoring rules or ledger entries changed.
