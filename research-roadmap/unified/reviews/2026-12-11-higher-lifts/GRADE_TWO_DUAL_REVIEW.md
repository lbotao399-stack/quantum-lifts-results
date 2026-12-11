# Complete invariant dual of the SO(19) grade-two quotient

The entire ordered weight `(8,8;2,2,2)` has 257 coordinates. The complete
scalar and dotted invariant dual has **10** dimensions. This supplies the
whole invariant input space for the proposed next-page adjoint construction;
it does not establish an adjoint identity or a higher differential.

The producer retains every incoming basis word for both dotted generators
and all four simple scalar generators. The six complete domains contribute
`2*82 + 4*194 = 940` literal equations. Their rational rank is 247. The saved
247-by-247 original minor has exact determinant

```text
1333735776850284124449081472843776
```

The ten rational kernel covectors have independent unit values on the full
free-coordinate list `54,97,98,118,123,130,131,168,206,256`. All 9400 exact
generator residuals vanish. No cochain averaging or idempotent is used.

The root reviewer independently enumerates the entire ordered bases and
implements all six literal generator actions without importing producer
code. Its complete twelve-term character calculation gives

```text
257 - 194 - 194 + 94 + 132 - 85 = 10
82 - 67 - 67 + 27 + 46 - 21 = 0
10 - 0 = 10.
```

The independent execution agrees on all complete incoming bases, every
native action column, all rational kernel coefficients and the full free
coordinates. A separate comparison recomputes the exact original rank minor
and all 9400 residuals. Both implementations use the repository's native
ordered trace conventions and python-flint rational arithmetic; this is an
independent implementation check, not a second derivation of those conventions.

Only the stable ordered basis and its stated dimension are read from
`p10/relations.json` in the earlier SO(15) archive. The reviewer also recreates
that basis from scratch and checks exact equality. No SO(15) relation,
coefficient, dual, source or correction is an input to this calculation.

## Exact artifacts

- Producer: `algorithms/higher_lifts_20261211/grade_two_dual_frame.py`.
- Complete packet: `algorithms/higher_lifts_20261211/so19-grade-two-dual-frame.json.gz`,
  SHA256 `c3e54a57b7b1d68e2aca580fe767cebb1407e253b7cd797f8f47e3fdcb85c442`.
- Independent source: `independent_grade_two_duals.py`.
- Independent execution: `grade-two-independent-duals.json`, SHA256
  `7c4660cbcea3e2c3f10f76450355cc7775573537b381cc7b4a591b8fc1915c10`.
- Packet comparison: `compare_grade_two_dual_frame.py` and
  `grade-two-dual-review.json`.

Run the two independent commands from the repository root, selecting fresh
receipt paths when rerunning:

```sh
python3 -B research-roadmap/unified/reviews/2026-12-11-higher-lifts/independent_grade_two_duals.py --out /tmp/grade-two-independent-duals.json
python3 -B research-roadmap/unified/reviews/2026-12-11-higher-lifts/compare_grade_two_dual_frame.py --packet algorithms/higher_lifts_20261211/so19-grade-two-dual-frame.json.gz --independent /tmp/grade-two-independent-duals.json --out /tmp/grade-two-dual-review.json
```

The complete raw adjoint identities, grade-four finite-relation descent and
the original source contraction remain unproved. This result earns zero
additional gate points.
