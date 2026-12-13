# Nineteen explicit classes in the complete mixed length-six block

At dotted-first weight `(6,5,1,0,0)` and letter length six, the complete
classical cohomology has dimension **19**. This follows from nineteen
explicit native-closed representatives with a nonzero integer Cartan minor,
together with the independent complete-space upper bound

\[
5292-1722-3551=19.
\]

Both conjugation parities and all finite-colour relations remain included.
The constructive proof also fixes the outgoing classical rank at **3551**,
independently of any calculation at length seven.

## Complete construction and exact normalizations

The first dotted ghost jets are denoted `c_+` and `c_-`; `phi_1` is the
undifferentiated scalar. Start with the three closed two-letter traces

\[
\operatorname{Tr}(c_+c_-),\qquad
\operatorname{Tr}(\phi_1c_+),\qquad
\operatorname{Tr}(\phi_1c_-).
\]

The plus and minus translations on a relative Taylor letter with jet
indices `(a,b)` multiply the next jet by `a+1` and `b+1`, respectively.
The dotted lowering operator replaces `(a,b)` by `(a-1,b+1)` with
coefficient `b+1`, and gives zero for `a=0`. All three operators obey the
even Leibniz rule on the entire product of traces.

Each table row below gives `(a,b,n,k,branch,j)`. First couple two copies of
the first trace by the complete sum

\[
\sum_{i=0}^{k}(-1)^i\binom{k}{i}
 \partial_+^{a-i}\partial_-^i\operatorname{Tr}(c_+c_-)
 \partial_+^{b-k+i}\partial_-^{k-i}\operatorname{Tr}(c_+c_-).
\]

Its highest weight is `m=a+b-2k`. For the `plus` branch, the third trace
factor is `n` plus derivatives of `Tr(phi_1 c_+)`, of highest weight
`ell=n+1`. For the `minus` branch it is the following difference, of
highest weight `ell=n-1`:

\[
\partial_+^n\operatorname{Tr}(\phi_1c_-)
 -\partial_+^{n-1}\partial_-\operatorname{Tr}(\phi_1c_+).
\]

Apply `i` dotted lowerings to the complete coupled pair and `j-i`
lowerings to the scalar trace factor, multiply those results by

\[
(-1)^i\binom ji(m-i)!(\ell-j+i)!,
\]

and sum over every `i` from zero through `j`. Divide the resulting complete
integer trace polynomial by the signed divisor in the table. This fixes
all nineteen representatives exactly, with first lexical coefficient
positive and greatest common divisor of their coefficients equal to one.
There is no omitted contraction or component.

| Representative | a | b | n | k | Branch | j | Signed divisor | Trace monomials | Cartan monomials |
|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| 1 | 0 | 2 | 4 | 0 | minus | 2 | 48 | 84 | 1344 |
| 2 | 0 | 3 | 3 | 0 | plus | 3 | 432 | 119 | 2176 |
| 3 | 0 | 3 | 3 | 0 | minus | 2 | 48 | 84 | 1424 |
| 4 | 0 | 4 | 2 | 0 | plus | 3 | 3456 | 93 | 1952 |
| 5 | 1 | 1 | 4 | 0 | minus | 2 | 24 | 94 | 1280 |
| 6 | 1 | 2 | 3 | 0 | plus | 3 | 144 | 246 | 2772 |
| 7 | 1 | 2 | 3 | 0 | minus | 2 | 16 | 180 | 1858 |
| 8 | 1 | 2 | 3 | 1 | minus | 1 | 8 | 144 | 1766 |
| 9 | 1 | 3 | 2 | 0 | plus | 3 | 144 | 268 | 3282 |
| 10 | 1 | 3 | 2 | 1 | plus | 2 | -16 | 244 | 3012 |
| 11 | 1 | 3 | 2 | 1 | minus | 1 | -4 | 152 | 1582 |
| 12 | 1 | 4 | 1 | 1 | plus | 2 | -144 | 164 | 2148 |
| 13 | 2 | 2 | 2 | 0 | plus | 3 | 384 | 165 | 2416 |
| 14 | 2 | 2 | 2 | 2 | minus | 0 | 8 | 60 | 1152 |
| 15 | 2 | 3 | 1 | 1 | plus | 2 | -16 | 264 | 3272 |
| 16 | 2 | 3 | 1 | 2 | plus | 1 | 4 | 210 | 2824 |
| 17 | 2 | 3 | 1 | 2 | minus | 0 | 4 | 84 | 1320 |
| 18 | 2 | 4 | 0 | 2 | plus | 1 | 48 | 105 | 1650 |
| 19 | 3 | 3 | 0 | 2 | plus | 1 | 8 | 76 | 1404 |

The allowed couplings exhaust this prospective three-factor construction:
`a+b+n=6`, `a<=b`, `0<=k<=min(a,b)`, with odd `k` excluded when `a=b`, and
`abs(m-ell)=1`, `j=(m+ell-1)/2`. Exhausting this construction alone is not
used as a completeness theorem for native cohomology.

## Literal verification and independence

Every one of the **2,836** trace monomials is retained in `closed_six.json`.
Two independent native coefficient implementations agree on each complete
classical image and each diagonal polynomial; the generator splitting
rules are also compared against the pinned native `full/letters.py`.
All nineteen complete classical residuals and dotted raising residuals are
exactly zero. Their complete Cartan polynomials contain **38,634** stored
nonzero coefficient entries in total.

The first two diagonal entries are independent and the third is their
negative sum. The selected nineteen coefficient rows are fully labelled
by scalar jet, diagonal entry, and ordered odd ghost factors in
`cartan_minor.row_labels`. The entire integer matrix is saved in
`cartan_minor.matrix`. Its exact determinant is

\[
-84495767949234467194240606666752\ne0.
\]

Integer fraction-free elimination and a separate rational Gaussian
elimination give this same determinant. The finite-field row search only
chooses the displayed minor; no modular zero is used as an exact zero.
Every classical boundary has zero Cartan image by the full native graded
commutator identity. Therefore this determinant proves nineteen independent
nonboundary classes over the rationals, with all finite-colour relations
respected. The independently certified complete-space upper bound of
nineteen then proves that these representatives form a basis of this
specific rotation-highest-weight cohomology block.

All representatives lack the second and third scalar-flavour slots.
The higher bare native supercharge terms require those slots, so the
representatives admit formal closed completions with zero higher
corrections. Exclusion of incoming higher-page boundaries additionally
uses the inherited complete pagewise Cartan-descent theorem. This is not a
new physical operator, instanton, chaos, or global-census result.

## Reproducible packet

`closed_six_registration.json` fixes the recipes, normalization, source
hashes, resources, and acceptance condition before computation.
`closed_six.py` writes the complete representatives, all Cartan
coefficients, exact minor and checks to `closed_six.json`. Reproduce with:

```sh
python -B algorithms/su3_native_continuation_20261213/closed_six.py \
  --output /tmp/su3-closed-six.json
cmp /tmp/su3-closed-six.json \
  algorithms/su3_native_continuation_20261213/closed_six.json
```

This constructive evidence changes the canonical score by **zero**.
