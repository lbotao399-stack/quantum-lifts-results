# SU3 implementation supplement

This is the selected SU3 build for the timing panel. It supersedes the SU3 build in the [parent release](../README.md) before any registered SU3 candidate repetition. The Sp3 build remains at the original release. The same charge panel, original reference programs, output convention, exact rank method, independent check and timing conditions apply. The implementation uses no stored task data.

Three local optimizations account for the difference. A single trace is generated separately and compared to all cyclic and reversed rotations directly. Every trace in a proper multitrace has length at most the total length minus two. Sorting the combined list restores the original order. During jet enumeration, a new letter must leave at least one Taylor degree for every remaining slot. If the remaining theta count equals the remaining slot count the next bit must be one. Finally the two orientations of an evaluation edge share one short-integer pair. Each block of three factors has magnitude at most $250^3=15625000$ and fits in unsigned 32-bit arithmetic. The signed product of the two blocks uses 64-bit arithmetic with the bound in [the original proof](../PROOF.md). The compiler can prefer 512-bit vector instructions on the recorded machine.

The developer comparison produced byte-identical complete certificate text for the two builds. The supplementary build still regenerates and verifies all output for each cold process. Run from this directory with a new build path, a sealed source checkout as in the parent release, and CORE set to an available logical CPU.

~~~sh
sh build.sh /tmp/su3-build
for r in 1 2 3; do
    python3 -B ../../full_panel_timing_20261212/measure.py /tmp/source-release candidate SU3 "$r" "$CORE" "/tmp/su3-$r" --candidate /tmp/su3-build/su_driver
done
~~~
