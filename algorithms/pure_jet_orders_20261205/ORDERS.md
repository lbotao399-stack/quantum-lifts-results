# Native correction equations through the fifth page

The general trace kernel also acts on sources where a bare $Q_5$ is nonzero. The complete $(5,5)$ two-letter target has zero fifth incoming rank at three colours. [Displaced fan actions](FANS.md) · [Full finite-colour equations](TERMINAL_JETS.md)

For the [six-colour flavour singlet](README.md#an-actual-flavour-singlet-fifth-source), the coefficients $O_s$ below give the finite polynomial
$$
Q\bigl(O_0+\hbar O_1+\hbar^2O_2+\hbar^3O_3+\hbar^4O_4+\hbar^5O_5\bigr)=0 .
$$
Here $\hbar$ records the native quantum order and $Q$ is the full formal supercharge.

| $s$ | Monomials in $O_s$ | Nonzero coordinates in $Q_0O_s=-Q_1O_{s-1}$ |
|---:|---:|---:|
| 0 | 5304 | 0 |
| 1 | 13887 | 14040 |
| 2 | 90110 | 63898 |
| 3 | 140822 | 100645 |
| 4 | 20109 | 19434 |
| 5 | 86 | 86 |

Each $O_s$ has one double Taylor letter and otherwise linear letters. A bare $Q_i$ consumes $3i$ flavour slots on $i+1$ inputs. These inputs have at most $i+2$ slots, and $i+2<3i$ for $i\ge2$. The last coefficient has no flavour slots, so $Q_1O_5=0$. The independent calculation differentiates the literal monomials and evaluates the colour contractions of $Q_1$ by the reference trace-splitting rule. All $198103$ nonzero pairs of coefficients cancel exactly. Four flavour generators annihilate the leading polynomial, its colour conjugation is even, and direct diagonal evaluation of its 5304 terms gives $-18000$. [All six polynomials](data/fifth-chain) · [Independent substitutions](data/fifth-chain/independent.json) · [Leading symmetry checks](data/fifth-chain/flavour.json) · [Native fan selection](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/orthogonal_glueballs/so11_j36/README.md#source-and-corrections)

## Classical primitives and freely chosen corrections

In a maximal target, an adjacent exchange subtracts the graded transposition of the two linear letters. Replacing that pair by the corresponding double jet gives its $Q_0$ primitive, with the sign read directly from the native Taylor rule. Repeated equal odd letters give the single square term. Sorting each trace thus supplies a primitive and a graded-commuting remainder. If the remainder is a boundary only at the actual colour rank, the solver evaluates the finite trace identities and uses independent images of the complete double-letter source. For each step one can then add any cochain in the finite classical kernel at that grade. The solver tests closure after finite-colour evaluation. Its order limit is the least remaining theta multiplicity. [Trace recursion](trace_lift.py) · [Finite-colour preimages](finite_primitives.py)

For example, take the six-colour source above and add at step two the classically closed cochain
$$
S^2\operatorname{Tr}(\phi_1\psi^2)\operatorname{Tr}(\phi_1\phi_2)
\operatorname{Tr}(\phi_2^2)\operatorname{Tr}(\phi_3^2).
$$
Specialize all three scalars to $\operatorname{diag}(1,0,0,0,0,-1)$ and $\psi^2$ to this same diagonal times an independent odd generator. The coefficient of this generator and two interleaved dotted pairs is $2^4\cdot 2!\cdot3=96$. Thus the added cochain is nonexact. It changes nine coordinates in the next equation. A correction with six terms cancels all nine, and the following two corrections can be zero. As a finite-colour control, the code also constructs a four-term primitive of $S^3$ at $SU(3)$. Its formal residual is a five-term trace identity which vanishes at three colours and has a nonzero matrix-entry polynomial at four. [Original coefficients and independent substitutions](data/fifth-chain/free-example.json)

## Recursion for a supplied native action

For a target degree $(a,b,i,j,k)$ and length $Y$, every native degree in its chain is $(a+s,b+s,i-s,j-s,k-s)$ with
$$
-\min(a,b)\le s\le\min(i,j,k).
$$
At this grade the target has length $Y-s$ and the source has length $Y-s-1$. Negative lengths and lengths beyond the sum of the five degrees have zero dimension. Supply the finite cochain dimensions, the right-hand sides, and every action between nonempty source and target spaces. A zero action between two nonempty spaces needs an explicit zero matrix.

At a new grade the earlier coefficients already lie in an affine space. Substitute its particular vector and **all** its homogeneous columns into the new equation, adjoin the new $Q_0$ columns, and take the rational kernel. Inserting every kernel column back into the old affine chart gives the next complete chart. Conversely every solution of the enlarged system restricts to the old chart and solves this one new equation. This proves completeness by induction. If the right side lies outside the restricted image, a row covector annihilates all previous freedoms and all new columns and evaluates nontrivially on that side. [Equation assembler](correction_system.py)

The command <code>python -B correction_system.py input.json output.json</code> uses the fields <code>target_weight</code>, <code>target_length</code>, <code>finite_dimensions</code>, <code>actions</code> and <code>rhs</code>. Dimensions are pairs of source and target sizes in increasing dotted degree. Actions specify <code>input_grade</code>, <code>output_grade</code> and a matrix in the repository's <code>shape</code>/<code>entries</code> rational format. The final particular vector and homogeneous matrix are expressed in original input coordinates. The next-to-maximal $SU(N)$ trace backend constructs its actions from native letters. Beyond its domain, the block assembler uses supplied actions.

On the two registered complete $SU(3)$ and $SU(4)$ charge blocks, the recursive charts and direct joint kernels span the same spaces in all 46 page entries. All 39 distinct affine-prefix substitutions agree, including the original particular solutions up to homogeneous changes. [Complete packet checks](data/recursive-pages.json)

## Positive first and third differentials

The independent $SO(9)$ Pfaffian and adjoint reconstructions give $-42+45=3$ in the reversed trace order. Since $\operatorname{Tr}(\lambda_-\lambda_+)=-S$, the first differential has coefficient $-3$ on $S^5$. [Native first-order inputs](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/orthogonal_glueballs)

For $SO(11)$ choose the native basis of 29 independent finite-colour relations at degree $(4,4,2,2,2)$. Direct evaluation on distinct Cartan planes and an ordered trace expansion followed by the change of basis agree on every one of the $29\cdot257=7453$ coordinates. The rank is three. For the specified source, the relation freedom is exactly $29-3=26$. At the first three site coordinates the original relation indices $0,6,20$ have determinant $8153726976$. The entire first image equals 180 times relation 0 in all 257 coordinates. Its second pairing is 144. Hence
$$
d_3[O_0]=\bigl(-17280+180\cdot144\bigr)[S^6]=8640[S^6].
$$
Every one of the 26 free relation changes has zero second pairing. The native lower-page duals account for the classical primitives removed in this relation equation. Their direct checks use 39 and 1362 columns. The transposed third pairing independently gives the same coefficient on 18035 parents. [29 native rows](data/orthogonal/relation-rows.json.gz) · [Affine chart and separating covector](data/orthogonal/fibres.json) · [Lower-page replay](data/orthogonal/native-replay.json)

## Reproduction

Set <code>production</code> to the [pinned calculation checkout](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164) and <code>scratch</code> to an empty directory. Run from this directory.

~~~sh
python -B trace_lift.py --repository "$production" --six-colour-singlet --out "$scratch/chain"
for r in 0 1 2 3 4 5 6
do
  python -B review_lift.py --repository "$production" --colours 6 --weight 0 0 5 5 5 \
    --directory "$scratch/chain" --order "$r" --out "$scratch/check-$r.json"
done
python -B review_singlet.py --repository "$production" --source "$scratch/chain/O0.json.gz" \
  --terminal data/terminal.json --out "$scratch/flavour.json"
python -B freedom_checks.py --repository "$production" --out "$scratch/free"
python -B review_recursion.py --archive ../charge_fibre_discovery_20261205/data/su3.zip \
  ../charge_fibre_discovery_20261205/data/su4.zip --out "$scratch/pages.json"
for method in sites ordered
do
  python -B orthogonal_relations.py --repository "$production" --method "$method" \
    --out "$scratch/$method.json"
done
ortho="$production/algorithms/dual_singlets_20261118"
python -B "$ortho/orthogonal_glueball_first_pair.py" --colours 9 --power 5 --order 1 --out "$scratch/first.json"
python -B "$ortho/orthogonal_glueball_pair_replay.py" --case 9 5 1 --out "$scratch/first-check.json"
python -B "$ortho/orthogonal_glueballs/so11_j36/verify.py" --workers 1
python -B replay_orthogonal.py --repository "$production" --sites "$scratch/sites.json" \
  --ordered "$scratch/ordered.json" --first "$scratch/first.json" \
  --first-check "$scratch/first-check.json" --out "$scratch/fibres.json"
~~~
