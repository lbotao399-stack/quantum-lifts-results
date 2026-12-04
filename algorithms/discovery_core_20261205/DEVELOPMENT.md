# Development and rejected paths

The original `REGISTER.json` was written before the sparse implementation.
The known Sp3 and Sp4 complete native input maps, the existing optimized
baseline routine and their hashes were fixed there. Expected ranks are not
passed to the new algorithm.

1. Sparse modular Schur elimination passed 144 complete random/adversarial
   dense rank and original-minor determinant checks. The complete Sp3 Y8
   and Sp4 Y10 maps then completed with all pivots sparse. These initial
   observations were development runs, not a pre-frozen performance result.
2. Independent review identified an instrumentation error: transient sparse
   fill was not counted before pivot-row removal. The counter was repaired.
   Input prime/cap/integrality checks were also added before the paired
   native-int64 timing campaign began.
3. A later generic helper review found a narrow-integer dtype overflow on
   a direct non-native call. `REJECTED_DTYPE_REVIEW.json` preserves the
   counterexample. Native formal input is int64, so the completed production
   map calculations are unaffected. After the hash-pinned experiments
   completed, the wrapper was repaired by promoting signed entries before
   reduction and reducing unsigned entries before casting. Duplicate sums
   are performed only on safe int64 residues. The independent review then
   passed all 241 complete comparisons, including the rejected counterexample
   and all 24 duplicate/dtype cases. Executed-source archives retain the
   precise pre-repair wrapper used by the native-int64 campaigns.
4. The first arbitrary-precision C++ prototype used Boost headers. Compilation
   failed because `boost/multiprecision/cpp_int.hpp` was not installed. The
   prototype was ported to the existing system GMP C++ interface; no new
   mathematical dependency or remote solver was used.
5. The GMP implementation passed 45 independent FLINT exact rational-rank
   and original-integer-minor checks, including a pivot divisible by the
   modular prime. Independent review checked its row-scale determinant
   identity. Its bit counter was expanded to include products before
   cancellation, and duplicate-free CSR storage is sorted before processing.
6. The final exact files were frozen. All five complete native maps ran in
   fresh subprocesses. The replay checks every source hash again at the end,
   retains every source coordinate, and independently recomputes every
   original selected component minor. The complete receipts and executed
   source snapshot are under `certificates/exact/`.

Development timings are not substituted for the registered paired campaign.
The exact backend's complete-zero residual supplies its rational rank upper
bound; modular zero tests and the known answers are not used for that purpose.
