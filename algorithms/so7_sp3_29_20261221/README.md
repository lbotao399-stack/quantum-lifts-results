# The SO(7) and Sp(3) product rings through level 29

[Predictions](REGISTRATION.md) · [Classical ranks](CLASSICAL.md) · [First differential](FIRST.md) · [Product relations](RING.md) · [Weak-coupling tests](PHYSICAL.md) · [Run the checks](#replay)

Take $Sp(3)=USp(6)$. In the [ordered relative theory](../n4_d2_20261219/WARD.md) of undeformed $\mathcal N=4$ SYM, use the [marked-product and current hypotheses](../so7_sp3_window_20261221/MOMENTS.md). Include every derivative and every length through $j=2(E+J_L)=29$, with $E$ the energy and $J_L$ the left spin component. Include the unit. At **all 44,348 physical positions** the perturbative dimensions agree. The two truncated graded rings over Laurent series in the relative loop parameter $\hbar$ admit an isomorphism preserving the polarized defining traces.

| Dimension | $SO(7)$ | $Sp(3)$ |
|---|---:|---:|
| Classical | 12,423,506 | 12,412,940 |
| First pairs | 5,283 | 0 |
| All perturbative survivors | 12,412,940 | 12,412,940 |
| Products of protected traces before division, after removing state torsion | 12,412,274 | 12,409,644 |
| Simple zeros of those products | 345 | 2,975 |
| Laurent image including single traces and unit | 12,412,619 | 12,412,619 |
| Quotient | 321 | 321 |

The [calculation of relations](RING.md) identifies the **same kernel** of dimension $15\,428\,507-12\,412\,619=3\,015\,888$ on the two sets of marked expressions. The first quotient occurs at $j=26$. Every positive factor has $j\ge4$, hence $26+4>29$. Choose a graded complement to the product image at either end and any graded identification of those complements. All their products with positive levels vanish in the truncation. This extends the marked identification to the whole truncated ring. The choice on the complements is free. No finite-coupling pairing or continuation to $\tau\mapsto-1/(2\tau)$ is assumed or established, where $\tau$ is the complex Yang–Mills coupling.

## Which states remain outside products?

Letters $A,B,C,\ldots$ give row lengths $1,2,3,\ldots$ of the transposed Taylor diagram. The subscript is the number $Y$ of letters in the operator. Each of the three [registered translates](REGISTRATION.md) has exactly one surviving copy per type. The last row was unpredicted.

| $SO(7)$ | $Sp(3)$ | 26 | 27 | 28 | 29 | Total |
|---|---|---:|---:|---:|---:|---:|
| $DCCB_{10}$ | $CBBBB_9$ | 3 | 18 | 45 | 60 | 126 |
| $ECCB_{10}$ | $DBBBB_9$ | 0 | 0 | 6 | 36 | 42 |
| $DDCB_{10}$ | $CCBBB_9$ | 0 | 0 | 3 | 18 | 21 |
| $DCCBA_{10}$ | $CBBBBA_9$ | 0 | 0 | 0 | 6 | 6 |
| $ECCAA_{10}$ | $ECCAA_{10}$ | 0 | 0 | 18 | 108 | 126 |
| **Total** | | **3** | **18** | **72** | **228** | **321** |

At $ECCAA_{10}$ both stable images have dimension $87-16=71$. The [orthogonal](data/so7.json.gz) and [symplectic](data/sp3.json.gz) exact sequences add four and one. The first map to $DBBBAA_{10}$ has ranks three and zero, respectively. Thus
$$
SO(7):\ 75-3=72,\qquad Sp(3):\ 72-0=72,\qquad 72-71=1 .
$$
No positive-order product correction can reach a type with fourth row one. This common class is outside the span even after division. In contrast, the first four rows have an orthogonal classical product representative involving a factor that lifts.

## Tables

* [Native SO(7)](data/so7.csv.gz) and [native Sp(3)](data/sp3.csv.gz) give both classical quotients. Each of the earlier 50,482 rows is reproduced unchanged. The [paired table](data/native.csv.gz) gives the outgoing and incoming first ranks at all 72,265 rows.
* [Physical charges](data/physical.csv.gz) and [level totals](data/levels.csv) record the 1,312 classical discrepancies and the surviving spaces. [Magnetic](data/physical-magnetic.csv.gz) and [compact](data/physical-compact.csv.gz) tables keep both adjacent charges.
* [Product orders](data/orders.csv), [all marked ranks](data/marked.csv.gz), [by level](data/marked-levels.csv) and [compact quotient](data/outside.csv) give the 137 magnetic and 19 compact positions of the quotient. [Candidate physical partners](data/partners.csv) include negative and zero shifts.

## Replay

Run here with assertions enabled. Use Python 3.10 or later, python-flint, NumPy, SciPy, C++20, GMP with its C++ bindings, zlib, patch and Accelerate or OpenBLAS. Set `GMP_PREFIX` if needed. Each full matrix calculation uses a temporary directory. The fast product and physical audits use the standard library.

~~~sh
python3 -Bu so/replay.py
python3 -Bu sp/replay.py
python3 -Bu compare.py
python3 -BS products29.py
python3 -BS physical.py
python3 -BS review.py
python3 -Bu marked/remainders.py
python3 -Bu marked/planes.py
~~~

Compare the [orthogonal](so/receipt.txt), [symplectic](sp/receipt.txt), [state](comparison.txt), [product](orders.txt), [physical](physical.txt), [colour](marked/remainders.txt), [plane](marked/planes.txt) and [interlacing](review.txt) outputs. [review.py](review.py) reconstructs the two classical characters independently from the Taylor multiplicities. It checks the unique adjacent-pair decomposition of the difference and the five quotient characters at every physical position. Timings and memory counts depend on the host.
