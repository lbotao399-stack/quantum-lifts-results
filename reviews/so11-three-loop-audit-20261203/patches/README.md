# Two narrowly scoped corrections found during the audit

## JSON round-trip of a closed relation pattern

`orthogonal_relation_json.patch` applies to the public calculation at
`9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9` in this repository.

The in-memory recipe uses `('closed',)`. JSON reconstructs it as
`['closed']`. The original equality test therefore disables the closed-trace
factor when replaying saved SO(11) row 55. All 257 Cartan coordinates then
incorrectly vanish. Normalizing the pattern to a tuple fixes the problem:

```diff
-        self.closed=spec['pattern']==('closed',)
+        self.closed=tuple(spec['pattern'])==('closed',)
```

`check_closed_pattern_roundtrip.py` reconstructed the complete affected row
from its Pfaffian recipe with this one-line change. All 257 coordinates and
the second pairing agree exactly with the archived tuple-generated row;
87 coordinates are nonzero. Its first three coordinates are
`1152, -576, 288`, and its second pairing is zero.

The three-loop source uses rows 1, 9 and 18, none of which has this pattern.
The original complete proof replay therefore remains valid. The frozen
input archive is deliberately unchanged; the patch was tested in a
separate module. It also passes `git apply --check` against the pinned
source tree.

## Manuscript labels of the dual relation spaces

`manuscript_dual_space_labels.patch` applies to `main.tex` in the companion
repository `lbotao399-stack/All-loop-holomorphic-kernels`, at commit
`f927e3492c1c8b730026041478fcc8ab62741a4a`. It changes two subscripts in the
paragraph immediately preceding `eq-orthogonal-d3-chain`:

| Dual domain | Original printed length | Correct length |
|---|---:|---:|
| `(1,1,1;p-1,p-1)` | `2p` | `2p+1` |
| `(2,2,2;p-2,p-2)` | `2p+1` | `2p+2` |

These are pure-first-jet image spaces on which the dual functionals act.
They are not their one-second-jet predecessor spaces. In the SO(11), p=6
case the 29-dimensional relation space has length 14. The length-13
predecessor written in the original paragraph instead has 50
flavour-singlet, balanced-dotted-weight relations, or 15 after imposing the
dotted singlet:

```
2 + 10 + 10 + 8 + 12 + 8 = 50;
1 + 10 + 3 + 12 + 8 + 1 = 35;
50 - 35 = 15.
```

Two separate character calculations give these numbers. The source code
checks the correct length-14 space and the correct dimension 29, so this
publication correction does not change the quotient calculation.

These patches are supplied as reviewable changes to immutable historical
sources. They do not silently rewrite those sources or alter their hashes.
