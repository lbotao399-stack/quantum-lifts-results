# The 174-dimensional scalar target has zero cohomology

The classical differential $Q_0$ replaces the single second jet by its ordered commutator. In ordinary flavour type $(4,3,3,3)$ it maps the 999 native predecessors onto **all 174 scalar cochains**. In particular the 34-term substitution of the level-36 marked product has a rational primitive. [Original substitution](../substitution.json) · [Source basis](FRAMES.md)

At 180 integral first-jet assignments the matrix contains $999\cdot180=179820$ rational evaluations. Each row has denominator 1, 27 or 81 as prescribed by its trace or Albert contraction. For the 174 selected source rows and evaluation columns, the determinant **including these denominators** is

$$
\det=724\pmod{1009}.
$$

The character dimension is 174. The selected evaluations therefore separate every scalar cochain and the selected images are a rational basis. It follows that

$$
\operatorname{rank}_{\mathbb Q}Q_0=174,\qquad
\dim_{\mathbb Q}\ker Q_0=999-174=825,\qquad
\dim_{\mathbb Q}\operatorname{coker}Q_0=174-174=0.
$$

Solving on those 174 columns gives the 174 nonzero native coefficients of the actual scalar's primitive. Substitution gives an integer residual of zero at all 180 assignments after clearing the recorded denominators. For each of the 825 remaining source coordinates, subtract its unique combination of pivot sources with the same image. These vectors have the identity matrix on their free coordinates. All $825\cdot180=148500$ image coordinates vanish exactly. Every primitive of the same target is obtained by adding an arbitrary rational linear combination of these vectors. [Action](data/action.json.gz) · [Primitive](data/decision.json.gz) · [Homogeneous solutions](data/kernel.json.gz)

The independent evaluator inserts the literal commutator in ordered traces and contracts the cubic graphs against separate integral corner tensors. It reproduces all **998001** source-minor entries and **179820** exact action entries. The three substituted scalars also agree in all $3\cdot180=540$ positions with the original modular calculation. [Independent receipt](data/independent.json)

The source of this particular scalar test is the one-marked degree-thirteen sector. The original marked product still has the other scalar substitutions of types $(5,3,3,2)$ and $(5,4,3,1)$ and its full middle boundary question remains open.

## Reproduction

With NumPy, SciPy and python-flint installed, run from this directory

```sh
python -B verify_frames.py
python -B decision.py
python -B verify_decision.py
python -B kernel.py
```

For a new reconstruction of every native entry, use a scratch directory for checkpoints and finish with the independent comparison.

```sh
scratch=$(mktemp -d)
python -B actual_integer.py --checkpoint "$scratch/actual.json" --out "$scratch/actual.gz"
python -B literal_traces.py --action data/action.json.gz --checkpoint "$scratch/trace.json" --out "$scratch/traces.json"
for kind in 3 4 closed gram
do
    python -B literal_graphs.py --kind "$kind" --checkpoint "$scratch/$kind.json" --out "$scratch/$kind.gz"
done
python -B verify_decision.py --actual "$scratch/actual.gz" --traces "$scratch/traces.json" \
    --graph "$scratch/3.gz" --graph "$scratch/4.gz" --graph "$scratch/closed.gz" --graph "$scratch/gram.gz"
```
