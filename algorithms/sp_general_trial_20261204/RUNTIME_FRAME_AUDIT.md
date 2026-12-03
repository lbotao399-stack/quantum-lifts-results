# Generic runtime native-frame dependency

This dependency evaluates the existing native matrix/exterior trace words.
Gauge colour dimension and modulus are runtime arguments. It contains no
target weight, candidate, identity, frame, expected rank or cohomology answer.
The wrapper never compiles from a solver path. This is a correctness and
portability control, with no new physical result or performance claim.

## Exact arithmetic and the ABI

The exterior alphabet has at most 14 generators and the requested degree is
at most 9, as in the original evaluator. A wedge product coefficient has at
most `binomial(9,4)=126` signed products. All stored matrix/exterior residues
are in `[0,p-1]`; every input residue is checked. The runtime colour dimension
and modulus satisfy `1 <= colours <= 2^31-1` and `2 <= p <= 2^31-1`.

A matrix coefficient accumulator therefore satisfies

```
absolute partial sum <= 126 * colours * (p-1)^2 < 2^100 < 2^127.
```

The scalar product has the same bound without the colour factor. A trace
sum satisfies `colours*(p-1) < 2^62`. Every accumulator is reduced modulo
`p` before storage. The narrower signed-64 branch is used only after an
unsigned-128 calculation proves that its exact absolute bound is at most
`2^63-1`. Consequently neither signed-64 nor signed-128 overflow occurs.
Changing matrix-loop order cannot change these exact residues.

Every allocation extent and concatenated matrix extent is checked against
`size_t`; letter parity, canonical offsets, exterior degree, word shape,
letter indices and trace delimiters are validated. The Python wrapper
rejects noninteger or out-of-range dimensions and pointers before ctypes
conversion. As with the original C interface, callers must supply buffers
of the declared lengths; raw pointers do not encode allocation ownership.
The unchanged native serializer supplies contiguous arrays with these
lengths, and the prospective launcher makes the dependency/source tree
read-only before any task calculation.

The wedge sign counts inversions between the left and right disjoint masks.
The combination ordering, matrix product, ordinary colour trace, graded
product of traces and prefix cache are the original native convention. No
operator or differential normalization changes.

## Fail-closed use

```
SP_GENERAL_REQUIRE_RUNTIME_FRAME=1
SP_GENERAL_FRAME_LIBRARY=/absolute/path/runtime_frame.so
SP_GENERAL_FRAME_SHA256=<the exact binary SHA256>
```

The adjacent `runtime_frame.so.build.json` must authenticate that binary,
the current C++ and Python wrapper sources, runtime ABI 1, and the absence
of target-specific compilation inputs. Missing configuration, a missing
manifest or any hash mismatch fails before loading a library. Compilation
is available only through the explicit generic preparation command, which
has no rank, prime, weight, frame or candidate parameter.

## Complete accepted-Sp3 control

The check uses the already accepted Sp3 native weight `(3,3,5,0,0)`, lengths
8, 9 and 10. It authenticates the full prior packet, then compares **every
literal word and every native evaluation coordinate** at all 736 samples
and all four proof primes. Selected-minor entries are not the coverage
limit.

| Check | Exact count |
|---|---:|
| Literal word coordinates compared with the original evaluator | 83,225,292 |
| Logical formal-cochain coordinates covered | 65,184,404 |
| Independent dense NumPy exterior/matrix coordinates | 215,584 |
| Arbitrary-integer coordinates at modulus 2,147,483,647 | 16 |
| Invalid configurations/arguments rejected before ctypes | 23 |

All checks passed. The large-modulus controls exercise the signed-128
accumulator and compare with independent arbitrary-precision arithmetic.
Subprocess construction was disabled during the evaluation checks; no
task-time compiler or other subprocess was called. The accepted control
contains all 65, 181 and 174 finite-identity directions respectively; no
new Sp4 or higher-rank target was evaluated.

The full compact receipt and generic build record are in
`controls/runtime_frame_v1/`. Their source/binary pins are:

| Item | SHA256 |
|---|---|
| `runtime_frame.cpp` | `0cba3375c99279a46483eb29e174670cecb1aa087e504dee4f8333aa59a22d54` |
| `runtime_frame.py` | `d121fb42bfb80be2ef275a78b47bf097d619466ebd59f390677dac6bde4c9cbd` |
| `verify_runtime_frame.py` | `ff192aa05953a3a25fe5f174d43abcfaca8d74fdce680a2b4023919fa52c0bac` |
| Generic local shared object | `f196f22965573812ca9c211275b34325afeca231ed15bad4ca45e4403f8107fd` |
| Build manifest | `968cfd7c6d63cabda8dacf12196520c35509abcde65e4c178a80b9b7390127c3` |

The full control took 250.394730101 wall seconds and 250.287860918 process
CPU seconds. These include two evaluators and independent controls and are
not a solver benchmark. Recompilation on another platform produces its own
binary pin; the pre-disclosure preparation and manifest must precede any
new task-specific mathematics.
