# Complete spin sectors and contact terms

[Result](README.md) · [Colour derivative](konishi.py) · [Trace columns](../short_pairs.py) · [Contacts](contacts.py) · [Full ranks](spectrum.py) · [Leading ranks](leading.py) · [Later terms](later.py) · [Overlaps at 18](overlap.py) · [Verifier](verify.py) · [Pins](inputs.sha256) · [Receipt](receipt.txt)

Run `python3 -B massey/verify.py` in the quantum fortuity directory with Python 3.13 and python-flint, assertions enabled. The calculation uses integer elimination and exact fractions. The [two-loop certificates](../birth.json.gz) are replayed on all word columns. No previous rank tables are used to construct kernels.

## Full complex

Use the [slot and letter conventions](../LEIGH.md#counting-the-full-spin-sector). For level 14 set $g=0$, and for level 15 set $g=1$. A row $p$ in the calculation at grade $q$ has
$$
 \Theta=7-g-3p,\qquad n_+=p+g,\qquad n_-=p,\qquad Y=q-p .
$$
Here $\Theta$ counts scalar slots, $n_\pm$ are dotted degrees and $Y$ counts letters. Grades five, six and seven suffice. Take the difference between magnetic multiplicities at $(n_+,n_-)$ and $(n_++1,n_--1)$ to select right spin $g/2$. At both weights in grades five and six the largest three slots total at most five. This is checked on every word, and the total slot count never exceeds seven. Therefore the split and triangle determine the entire incoming and outgoing matrices.

Give each row its factor $(\hbar c_1/c_0)^p$ over Laurent series. With it removed, write $D$ for the stacked matrix with $D_0$ on the diagonal and $D_1$ going down one row. Work in cyclic trace words with every [finite identity](../CENSUS.md#trace-identities-and-spin) in each row. For each of the two magnetic weights [the pencil test](../CENSUS.md#why-specializing-the-colour-works) verifies that every kernel vector before identities at parameter four comes from a regular family. For $U$ the words, $I$ the identities and $F=U/I$, the number outside the comparison is
$$
 \operatorname{rank}D_U-\operatorname{rank}D_F-\operatorname{rank}(D_U|_I).
$$
Indeed the obstruction of a finite cycle is exactly its variation in $D_U U\cap I$ modulo $D_U I$. All finite boundaries lift to universal boundaries. The full signed calculation computes this expression independently of taking incoming ranks for the finite cohomology dimension.

A phase such as $210$ gives the three exponents for independent cube roots acting on the scalar flavours. The two entries in each column refer to positive and negative charge conjugation respectively. Phase multiplicity is in the third column. Products are counted after removing extensions. Every translation at these charges extends.

| Level | Phase | Multiplicity | Survivors $+,-$ | Outside $+,-$ | Products $+,-$ | Primitive $+,-$ |
|---|---|---:|---:|---:|---:|---:|
| 14 | 100 | 3 | 11,4 | 9,0 | 5,0 | 4,0 |
| 14 | 211 | 3 | 16,9 | 8,0 | 4,0 | 4,0 |
| 14 | 220 | 3 | 9,2 | 7,0 | 3,0 | 4,0 |
| 15 | 000 | 1 | 30,9 | 0,9 | 0,8 | 0,1 |
| 15 | 111 | 1 | 44,16 | 3,12 | 0,8 | 3,4 |
| 15 | 210 | 6 | 33,8 | 1,7 | 0,6 | 1,1 |
| 15 | 222 | 1 | 29,2 | 0,0 | 0,0 | 0,0 |

## Why there are no missing product corrections

In grade six the excess of $\Theta+n_++n_-$ over length is one on every row. Every letter contributes at least one to the former. A translation uses up the whole excess, leaving only undifferentiated scalars and first ghost jets in its parent. Those words are universally closed. A binary product splits the excess as zero plus one. The zero-excess leg is universally closed for the same reason.

An input with up to three letters on a leg has at most four letters in any output. There is no identity there at four colours. Thus all finite cycles on such a leg lift in words at the specialized parameter. The marked product of two such lifts is a word cycle, and regularity of the **total** kernel suffices for extension. This covers all products beginning after the first row, since at most five letters then split into two positive lengths of at least two. It also handles a $3+3$ split on row zero.

The remaining split is $4+2$. Only a length-four leg with excess one can have a nonzero variation before identities. Its variation has only the five-letter split term, as the higher outputs have at most four letters. On that term the excess vanishes. Thus every possible product obstruction is the **ordinary product** of this split with the other length-two leg. The endpoint slot argument excludes any marked correction to the obstruction. Enumerate all phase and dot splits, retaining all length-four leading terms with a full finite completion. Adjoin these obstruction columns to $D_U I$. This computes the full product image, including all combinations with vanishing leading reductions, over Laurent series. It bypasses the need to guess the contact terms on a product of closed states. Grouping the factors covers higher products.

[The separate leading calculation](leading.py) divides row zero by identities and incoming tree columns. It constructs the leading solutions by both a stacked matrix and elimination starting at the last row. The two spans agree before quotienting. Compare with the universal image, all proper survivor products and translations. Enlarging the denominator further to all classical products leaves fifteen of the thirty projected primitive singlets, and nine of the nineteen projected primitive doublets. The fifteen scalar triples and ten projected doublets span exactly the respective differences. Their independence persists even allowing all tree ancestors in place of the extending classes.

The six further singlets and one further doublet in the full counts are supplied by the [explicit later representatives](SPIN.md). For the negative neutral doublet the entire finite space has dimension nine and the product span has dimension eight. There is no extending direction. The relation with coefficients $120,72$ is checked modulo actual boundaries by stacking the whole incoming differential with the identities.

## Contact terms

The calculation gives small explicit cochains even without selecting a universal representative of the marked multiplication. For a left column $x$ and an endpoint $a$ the correction $y$ in [the insertion test](contacts.py) obeys
$$
 D_1(x a)-(D_1 x)a=-D_0 y,\qquad D_1 y=0
$$
for the short columns in the table below. Insert in place of each matching undifferentiated dual, adding both matches for a repeated scalar. Move the right factor to the insertion point with its fermion sign. For $A$ matched to $X$, let $Y_\pm=\partial_\pm Y$ and $L_{pm}=\partial_+^p\partial_-^m c/(p!m!)$. Use ordinary matrix commutator and anticommutator on the printed words.

| Right endpoint | Replacement of $A$ |
|---|---|
| $t_{XY}$ | $[Y_-,L_+]-[Y_+,L_-]$ |
| $G_+^X$ | $2\{L_{20},L_-\}-\{L_{11},L_+\}$ |
| $\operatorname{curl}G^X$ | $-\tfrac83(L_{20}L_{02}+L_{02}L_{20}-\tfrac12L_{11}L_{11})$ |

Use the substitution on both the leading and correcting coefficients of the short preimages. Add each output one order later with the factor $\hbar c_1/c_0$. The verifier checks the displayed identities for the inputs used, and checks every spin and all orders on the resulting operators. For the [overlap computation](SECOND.md#when-the-scalar-trace-contains-the-active-flavour) with two duals the scalar insertion is used only for the **first** correction. The remaining equations are solved with every later word allowed.

The variation of each complete secondary operator agrees in universal words with the one required by the marked chain identity. Terms containing a tree identity times an endpoint have only scalars and ghost jets, so that variation is fixed without further marked terms. Consequently any difference from a prescribed marked representative lies in the universal kernel. Regularity puts it in the comparison image. Where the image is zero this proves equality on finite cohomology itself. No assertion is needed about equality of the cochain products on general nonclosed inputs.
