# Rank two through level 31

[Continue to level 32](level32/README.md) · [State ranks](RANKS.md) · [Marked products](PRODUCTS.md) · [Three paths](PATHS.md) · [Mixed product](MIXED.md) · [Physical test](PHYSICAL.md)

For $Sp(2)=USp(4)$ the flavour singlet at level 30 has a first differential of rank one. Six more components pair at level 31. The isomorphic Lie algebra of $SO(5)$ has the same state ranks. The two defining traces give **different regular lattices** under identical labels. Through level 31 the [common Laurent kernel](boundary/README.md) has dimension 28,465,525. Through 29 the [regular comparison](PRODUCTS.md#the-two-regular-lattices) gives 6,186 simple poles and 6,186 simple zeros. A new class at level 24 survives on the Cartan outside the marked image.

Use level $j=2(E+J_L)$ with cusp energy $E$ and left spin component $J_L$. The counts include the unit. The eleven-group census counts this Lie algebra once.

| Cumulative through 31 | Count |
|---|---:|
| Native charges | 8,414 |
| Blocks, including empty | 101,339 |
| Nonempty cohomology blocks | 25,814 |
| Finite cochains | 4,012,298,850 |
| Classical cohomology | 16,103,640 |
| Stable image | 16,080,725 |
| Proper products | 16,088,920 |
| Quotient by products and dotted derivatives | 3,489 |
| Formal survivors | 16,103,626 |

[Native blocks](data/sp2-31.csv.gz) · [Taylor diagrams and representatives](data/sp2-31.json.gz) · [Classical totals](data/sp2-31-summary.json) · [Survivors by weight](data/physical.csv.gz) · [Levels](data/levels.csv)

## Product comparison

The reduced image is taken after cancelling state pairs. Simple gains count independent marked products with a zero of order one in the loop parameter $\hbar$. The Laurent image includes these gains. The last column counts survivors outside that image.

| Through | Survivors | Reduced | Simple gains | Laurent image | Kernel on each side | Outside |
|---:|---:|---:|---:|---:|---:|---:|
| 26 | 1,527,935 | 1,526,546 | 1,311 | 1,527,857 | 1,545,154 | 78 |
| 27 | 2,469,653 | 2,467,298 | 2,139 | 2,469,437 | 2,808,756 | 216 |
| 29 | 6,360,827 | 6,353,666 | 6,186 | 6,359,852 | 9,068,655 | 975 |
| 30 | 10,140,586 | 10,127,746 | 11,127 | 10,138,873 | 16,119,817 | 1,713 |
| 31 | 16,103,626 | 16,080,718 | 20,139 | 16,100,857 | 28,465,525 | 2,769 |

Through 27 every product involving a complement and a positive-level factor is truncated. Through 31 [two Ward operations](boundary/README.md) prove the identical-label isomorphism of the marked Laurent subalgebras. In both harmonic presentations the [divided boundary at level 30](boundary/SECOND.md) requires $Q_2$ for closure. The extension to mixed products is open. These statements concern the formal relative complex. The physical S-duality transformation at inverse couplings is undetermined.

## Replay

Use Python 3.11 or later with NumPy and python-flint, a C++20 compiler, patch and Accelerate or OpenBLAS. Run in this directory with assertions enabled. The first seven commands use the recorded classical table. The last rebuilds the two finite-colour frames in temporary directories.

~~~sh
python3 -Bu run.py --audit
python3 -Bu pages.py && python3 -Bu physical.py
python3 -Bu first.py && python3 -Bu mixed.py
python3 -Bu ordered.py
python3 -Bu plane_check.py
python3 -Bu lattice.py
python3 -Bu boundary/verify.py
python3 -Bu run.py
~~~

| Check | Read the output |
|---|---|
| Independent root denominator and native multiplicities | [native.txt](native.txt) |
| State and marked shifts | [pages.txt](pages.txt) |
| Compact and magnetic reconstruction | [physical.txt](physical.txt) |
| Matrix-unit colour, singlet and paths | [first.txt](first.txt) |
| Mixed product and Cartan restriction | [mixed.txt](mixed.txt) |
| Both ordered first remainders | [ordered.txt](ordered.txt) |
| Diagonal ranks and propagated relations | [plane.txt](plane.txt) |
| Relative elementary divisors through 29 | [lattice.txt](lattice.txt) |
| Both lowerings, harmonic signs and three-input coefficients | [receipt.txt](boundary/receipt.txt) |

The [product](REGISTRATION.md), [singlet](SINGLET.md), [path](CHANNELS.md) and [mixed](MIXED-TEST.md) predictions are preserved as submitted. Each identifies the data already known at registration. The evaluation of the ordered kernels uses the [operator conventions](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels). The [Feynman-diagram repository](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams) treats the graph kernels. This directory contains the finite-colour application and the cohomology tests.
