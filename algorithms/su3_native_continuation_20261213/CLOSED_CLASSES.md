# Two explicit classes in the complete mixed length-five block

At dotted-first weight `(6,5,1,0,0)` and letter length five, the complete
classical cohomology has dimension **two**. The two explicit representatives
below have independent nonzero Cartan coefficients. Together with the
independently certified upper bound `2166−442−1722=2`, they constitute a
complete basis of this rotation-highest-weight cohomology block. Both
conjugation parities remain included in the native upper bound.

## Exact representatives in the unchanged relative-jet convention

The symbols `c_+` and `c_-` below are the first two dotted jets of the
relative ghost, and `phi_1` is the undifferentiated first scalar. The trace
is the unchanged defining three-colour trace. The derivatives act on the
entire following gauge-invariant trace. On a relative Taylor letter with
dotted indices `(a,b)`, the plus derivative multiplies the next jet by
`a+1`; the minus derivative multiplies it by `b+1`.

The first representative is

\[
\sum_{i=0}^{3}(-1)^i\binom3i\,
\partial_+^{3-i}\partial_-^i
  \operatorname{Tr}(c_+c_-)
\;\partial_+^{i+1}\partial_-^{3-i}
  \operatorname{Tr}\!\left[\phi_1(c_+c_--c_-c_+)\right].
\]

The second representative is

\[
\sum_{i=0}^{3}(-1)^i\binom3i\,
\partial_+^{4-i}\partial_-^i
  \operatorname{Tr}(c_+c_-)
\;\partial_+^i\partial_-^{3-i}
  \operatorname{Tr}\!\left[\phi_1(c_+c_--c_-c_+)\right].
\]

The two trace factors before differentiation are dotted singlets. Their
first ghost jets and scalar are classically closed. The three antisymmetric
dotted contractions leave one uncontracted plus derivative, giving the
highest dotted weight `(6,5)`. Translation on gauge-invariant relative
polynomials commutes with the classical action; at the generator level its
commutator is an infinitesimal gauge action.

The computation additionally verifies these statements literally, without
depending on the abstract translation argument. It expands every trace
coefficient and evaluates the complete classical differential and dotted
raising operator:

| Representative | Native trace monomials | Nonzero classical residual terms | Nonzero raising terms | Cartan monomials |
|---|---:|---:|---:|---:|
| First | 888 | 0 | 0 | 6,020 |
| Second | 604 | 0 | 0 | 5,074 |

Two different coefficient engines agree on each literal classical image
and each diagonal polynomial before combining the representatives.
The splitting rule of every participating letter is separately compared
with the pinned native `full/letters.py`.

## Exact nonboundary and independence certificate

On the Cartan algebra, the first two diagonal entries are independent and
the third is their negative sum. Below, diagonal labels 0 and 1 denote those
two independent entries. Jet labels retain the native divided-Taylor
normalization. Fermionic factors are ordered as displayed.

| Cartan coefficient functional | First representative | Second representative |
|---|---:|---:|
| Scalar jet `(4,0)`, diagonal 0; ghost jets `(0,1),0`; `(0,4),0`; `(1,0),0`; `(1,0),1` | 2,304 | 0 |
| Scalar jet `(3,0)`, diagonal 1; ghost jets `(0,1),0`; `(1,0),0`; `(1,1),0`; `(1,3),0` | −1,008 | −288 |

Their integer determinant is

\[
2304(-288)-0(-1008)=-663552\ne0.
\]

Every classical boundary has zero Cartan restriction because the literal
classical action is built from graded commutators. The displayed determinant
therefore proves both nonexactness and linear independence over the
rationals, with every finite-colour trace relation already respected.
No modular reconstruction or probabilistic zero is needed for this lower
bound.

Both representatives contain no second or third scalar-flavour slot.
Every higher native bare supercharge term consumes those flavour slots, so
its action is excluded by the complete charge inventory. Their displayed
representatives are therefore formal closed completions with zero higher
corrections. Excluding all incoming higher-page images uses the repository's
previous complete pagewise Cartan-descent theorem; it is not a new physical
operator comparison. No instanton or finite-coupling energy statement is
made here.

## Complete files and provenance

`closed_classes.json` stores all 1,492 trace monomials and all 11,094 Cartan
monomials, the native letter dictionary, both coefficient witnesses, source
hashes, and exact checks. No representative or diagonal polynomial is
represented only by a hash. The compact formulas above reproduce their
unchanged integer normalization.

The construction was registered in `closed_classes_registration.json`
before evaluation. The coefficient implementations in
`inputs/prior_literal/` are byte-identical copies of the separate public
branch at commit `1d0e229bdef90bbd69fd89329611846c6ec20768`, authenticated by
its manifest. They are inherited algorithms, not new scientific points.
This calculation supplies new explicit mixed length-five witnesses and a
coefficient-level check independent of the streamed native matrix kernel.
Earlier length-four results and pure-dotted length-five results from that
branch remain prior work and are not counted again.

From the repository root:

```sh
python -B algorithms/su3_native_continuation_20261213/closed_classes.py \
  --output /tmp/su3-closed-classes.json
cmp /tmp/su3-closed-classes.json \
  algorithms/su3_native_continuation_20261213/closed_classes.json
```

The constructive result earns no new canonical score gate by itself.
