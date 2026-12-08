# A complete native terminal basis in the F4 sixth-power source complex

In the classical complex of dimensions `10007 → 3720 → 704`, the final space consists of fourteen first jets of ordinary Taylor highest weight `(4,4,4,2)`. The selected native derivative minor has

$$
\det M_{704}=313\pmod {1009}.
$$

The published character gives dimension 704. The full native matrices and cubic tensors have denominators invertible at 1009. The minor therefore proves that these cochains form a basis over the rationals. Its columns select actual derivatives with respect to the 52 native colour coordinates of four first jets at five fixed integral assignments. Explicit native primitives now split the **entire 703-dimensional classical image**. [Character inventory](../f4_complete_source_20261124/second_source_inventory.json) · [Minor and original coordinates](data/minor.json) · [Rational right inverse](RIGHT_INVERSE.md)

| Independent rows | Count | Cumulative rank |
|---|---:|---:|
| Published trace and Gram basis | 543 | 543 |
| Published four-cubic rows | 48 | 591 |
| Four-cubic rows rebuilt from the public graph definitions | 110 | 701 |
| Six-cubic rows with candidate IDs 6, 20, 28 | 3 | 704 |

The four-cubic rows use the two original Albert corners. The six-cubic rows insert one additional pair of full invariant cubics between two aligned arms. The original inverse metric contracts their internal edge and raises the two outgoing legs, with coefficient one. Both halves retain the alternating four- and three-flavour contractions. Each polynomial is gauge invariant and has the stated highest weight. Replacing the commutator in either half by its native second jet gives a primitive with that polynomial as its classical image. [Registered contractions](registration.json) · [Original graph definitions](../f4_native_checkpoint_20261204/albert_bank/PROOF.md)

Each of the 113 added rows was recomputed by two implementations. One uses a reverse differentiation tape and the full cubic arrays. The other uses integer epsilon contractions and explicit bracket variations. For the six-cubic rows it reconstructs the additional tensor from the original cubic slices and inverse metric. The two evaluations agree on 117,520 terminal derivatives, 176,280 left primitive coefficients, 176,280 right primitive coefficients and 565 scalar values. The 591 starting rows use their published independent certificates. [Row digests](data/rows.json) · [Earlier native replay](../f4_tensor_independent_20261205/FIRST48_COMPLETION.md)

The packet includes all 270 completed candidate evaluations, including rows finished beyond the first decisive prefix. Only the registered order supplies pivots. The separate verifier reconstructs the minor, checks the gauge and flavour equations and both classical images, and rejects a repeated terminal row and an altered image coefficient. [Coefficient blocks](data) · [Verifier](verify.py)

## Exact Cartan evaluation

On the four original diagonal generators, the leading three- and four-dimensional trace Gram determinants are 1728 and 5184. In zero-based basis order, the complete evaluation has just three nonzero entries

$$
\ell_{0}=8957952,\qquad \ell_{61}=8957952,\qquad \ell_{90}=1244160.
$$

Each of the 542 selected trace products was expanded on all 20,736 flavour assignments. An independent calculation pairs 540 expansions by a transposition inside a commuting trace and evaluates the remaining two directly over the integers. All 161 selected cubic products contain a commutator. Thus Cartan evaluation of a terminal combination with rational coefficients is exactly `8957952*(c[0]+c[61])+1244160*c[90]`. The published rank-703 outgoing theorem identifies its kernel with the classical image. [Integral row](data/cartan.json) · [Cartan calculation](cartan.py) · [Earlier outgoing rank](../f4_complete_source_20261124/outgoing_rank_replay.json)

## Reproduction

From the repository root, with NumPy and python-flint installed, run

```sh
python3 algorithms/f4_terminal_saturation_20261205/verify.py
python3 algorithms/f4_terminal_saturation_20261205/cartan.py
```

With SciPy also installed, run `primitives.py` and `verify_primitives.py` in the same directory using Python. The two programs respectively reconstruct the rational right inverse and verify every trace coefficient and every marked graph type independently.

Both commands authenticate and reassemble the two existing native archives in temporary directories. To reproduce the new coefficient calculations, compile `../f4_tensor_independent_20261205/integer_reverse_right.cpp` and `half_oracle.cpp` as separate C++17 shared libraries with `-O3 -shared -fPIC`. With SciPy installed, `evaluate.py` builds the four- or six-cubic row files. `replay_rows.py` regenerates all selected coefficients by the other contraction path. The numerical prime certifies rational independence. The exact Cartan calculation uses integers throughout. The full middle basis and action on the full predecessor space remain open.
