# Independent SO(11), level 36 terminal and one-loop audits

This package audits the public undeformed N=4 SYM calculation at
`algorithms/dual_singlets_20261118/orthogonal_glueballs/so11_j36` in
`lbotao399-stack/quantum-lifts-results`, pinned to commit
`9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9`. It does not import that calculation's
trace canonicalizer, tree differential, quantum differential, homotopy, or
word enumerator into either independent checker.

## Exact terminal result

`independent_terminal.py` reconstructs the entire pure-gaugino terminal
sector and its one-second-jet predecessor. Its independent signed dihedral
orbit calculation imposes graded cyclicity and orthogonal reversal. Its
binary-necklace and multitrace enumeration gives:

| Quantity | Exact value |
|---|---:|
| Cyclic multitraces with six gauginos of each dotted sign | 345 |
| Orthogonal trace basis | 127 |
| Complete one-second-jet predecessor basis | 937 |
| Nonzero entries of the complete classical matrix | 983 |
| Rational classical rank | 126 |
| Stable terminal classical quotient dimension | 1 |
| Upstream homotopy columns checked independently | 127 |
| Distinct primitive words in those upstream columns | 233 |

The only remaining coordinate is the sixth power of the gaugino bilinear.
Every classical boundary has zero coefficient in that coordinate. Exact
column elimination also constructs an independent rational homotopy for
every other terminal word; all 127 equations are then differentiated again
and checked literally. This independently constructed homotopy is recorded
in `independent_terminal_homotopy.json`.

### Completeness of the predecessor enumeration

The relative complex excludes the undifferentiated gauge ghost. Every
admissible letter has strictly positive total jet degree. At dotted degree
`(6,6)` and zero scalar flavour degree, the terminal has twelve letters and
total jet degree twelve. Every letter is consequently a first dotted jet.
A classical predecessor has eleven letters and the same total jet degree;
it therefore has precisely one second dotted jet and ten first dotted
jets. The three possibilities for that second jet are `(0,2)`, `(1,1)` and
`(2,0)`. The source enumeration exhausts all three possibilities and every
trace factorization, rather than limiting itself to the 233 words selected
by the upstream homotopy.

The script uses the repository's divided-jet convention. In its serialized
alphabet `-` and `+` denote the two first dotted jets, while `u,v,w` denote
the three second jets. The classical equations used are exactly

```
Q0(u) = --;
Q0(v) = -+ + +-;
Q0(w) = ++.
```

All these letters are odd. The trace reversal sign for a word of length
`n` is `(-1)^(n(n+1)/2)`; a cyclic shift by `k` places has sign
`(-1)^(k(n-k))`. Odd trace factors anticommute. These identities, together
with the graded derivation rule, are implemented directly.

This result concerns the full **stable trace** sector. Absence of additional
finite-colour relations is a separate input, supplied by the broader
SO(11) relation-space audit. No finite-colour conclusion is silently inferred
from the stable calculation.

## Independent one-loop matrix calculation

`independent_q1_matrices.py` evaluates the colour operation using all 55
explicit real antisymmetric matrix generators of size eleven. The negative
dual pairing is chosen to reproduce exactly the archived completeness
tensor, not to rescale the differential. Every one of its `11^4 = 14641`
entries is checked:

```
-sum T[a,b] T[c,d] = delta[a,d] delta[b,c] - delta[a,c] delta[b,d].
```

The adjoint double commutator is checked on all 55 independent matrices:

```
-sum [T,[T,X]] = 18 X.
```

The three-flavour exterior polynomial is expanded independently. For either
ordering of the active matter fermion and its complementary scalar, the
three flavour signs are `-,+,-`. With the archived ordered dotted signs,
this gives the exact one-loop check

```
Q1 Tr(a A) = -36 Tr(-+).
```

The colour tensor and Casimir checks are exhaustive algebraic checks, not
random evaluations. In addition, all 159 complete single- and multitrace
controls from the public alignment script are evaluated in two independently
chosen six-generator exterior matrix assignments. The independent direct
sum over all colour generators agrees with the full upstream output
polynomial in each of these 318 exact integer comparisons. Each assignment
has 138 nonzero values. These extra evaluation comparisons are controls;
they are not described as a complete polynomial-identity proof in all
spectator matrices. All variable-length matrix products check integer
overflow bounds before evaluation.

## Why this active-pair audit covers the correction types

In the proposed SO(11) chain the successive total jet degrees are
`15,14,13,12`, and the respective letter counts are `14,13,12,11`. Each
monomial in each **complete correction sector** therefore has precisely
one second jet. An order-`r` bare kernel needs `3r` flavour slots among
`r+1` inputs; one second jet and otherwise first jets supply at most `r+2`.
For every `r >= 2`, `r+2 < 3r`. Thus all higher bare kernels vanish on these
sectors. The only active one-loop pair is a matter fermion with two flavour
slots and the complementary scalar with one flavour slot. Dotted-derivative
dressing of an active pair cannot occur here. This is a grading argument
about the full sectors, not just a test of the archived representative.

At the terminal primitive all flavour degrees are zero. Every positive
bare supercharge therefore vanishes, and the independent classical
homotopy supplies the literal last correction once the scalar obstruction
coefficient has been established separately.

## Reproduce

The terminal audit needs only Python's standard library:

```bash
python3 independent_terminal.py --exported upstream_terminal_map.json
```

The matrix audit additionally uses NumPy:

```bash
python3 independent_q1_matrices.py
```

The saved upstream exports are inputs, not trusted answers: every exported
terminal column is independently differentiated, and every exported
one-loop polynomial is compared with the direct matrix-generator result.
`export_q1_samples.py --source-directory /path/to/pinned/so11_j36` regenerates
the latter controls using the public runtime. The terminal export is
generated by the public `terminal_primitive.py --terminal-map` command.

## Limits

This package does not recompute a holomorphic Feynman integral or identify
the archived loop parameter with an independently specified physical
coupling. It validates the stored differential's colour, statistics and
terminal homotopy conventions. The finite-colour first-correction relation,
the full earlier-page annihilator and the three-loop coefficient `8640`
are addressed by the separate full-source and relation-space replays.
