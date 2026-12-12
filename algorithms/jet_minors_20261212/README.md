# Exact minor certificates on the single-theta face

These two C++17 solvers address the Sp3 and SU3 tasks in the [full-panel registration](../full_panel_timing_20261212/README.md). The SO11 solver is separate. Each executable is a single process. No scientific subtask is delegated to the launcher or to another process. The only run-time input used is the output path. Charges and conventions are specified by the panel, and comparison constants appear only as final assertions. The source path is accepted to match the registered launcher interface.

The mathematical output is an exact determinant expression with integer trace data and ordered row and column indices. The certificate encodes complete maps and all finite identities, including every nonbasis word. It also provides a primitive or fortuity cycle and its detector in the original Taylor convention. It does not require a rational reconstruction assumption. See [construction and decoding](PROOF.md) and [Cartan product formulas](CARTAN.md).

## Reproduction

Use the registered C++ compiler on a compatible x86-64 Linux host. In this directory check the source list and build generic executables once. The compiler receives no generated mathematical input. Keep the build directory separate from the sealed reference sources. Set CORE to the number of one available CPU. The /tmp run paths must be new.

~~~sh
sha256sum -c source.sha256
sh build.sh /tmp/jet-bin
m=../full_panel_timing_20261212/measure.py
for r in 1 2 3; do
    python3 -B "$m" /tmp/source-release candidate Sp3 "$r" "$CORE" "/tmp/sp3-$r" --candidate /tmp/jet-bin/sp_driver
    python3 -B "$m" /tmp/source-release candidate SU3 "$r" "$CORE" "/tmp/su3-$r" --candidate /tmp/jet-bin/su_driver
done
~~~

Prepare /tmp/source-release exactly as in the registration. The driver produces work/certificate.txt and work/result.json. The former is independent of elapsed times and can be compared byte for byte. The latter records mathematical postconditions and stage clocks. The outer accountant measures the full execution, including initialization, verification, output and process teardown.

## Development history

Development exercised explicit trace identities on both groups. Dense elimination of the large SU3 identity ideal was expensive. The final SU3 algorithm builds dual evaluations and independently counts dimensions by characters. An early Cartan experiment at length ten retained a truncated monomial set and found no separating rows. The released projection first closes the set under a raise followed by a lowering, proves the resulting lowering matrix has full column rank, and independently checks its annihilation. Test executions and development timings are ineligible for performance comparisons.
