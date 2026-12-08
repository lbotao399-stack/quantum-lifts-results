# Three-flavour cohomology at level 30

The seven letters, the spin label $2J$ and the classical differential $Q_0$ are those of the [level census](README.md). The following are multiplicities at flavour **highest weight**. The displayed cohomology is spanned by products of at least two universal closed traces of positive degree. The fortuitous and primitive quotients vanish on these columns. Each entry lists the multiplicities at $2J=1,3,5,7$ in order. All other spins in a completed column vanish. [Complete block inventory](data/level-coverage.json)

| Flavour highest weight | $Sp(3)$ | $G_2$ |
|---|---|---|
| $(13,1,1)$ | $(27,0,0,0)$ | $(7,0,0,0)$ |
| $(12,2,1)$ | $(46,25,0,0)$ | $(7,6,0,0)$ |
| $(11,3,1)$ | $(55,53,0,0)$ | $(6,10,0,0)$ |
| $(11,2,2)$ | $(19,58,0,0)$ | $(0,14,0,0)$ |
| $(10,4,1)$ | $(53,72,0,0)$ | $(5,10,0,0)$ |
| $(10,3,2)$ | $(30,122,9,0)$ | $(0,21,3,0)$ |
| $(9,5,1)$ | $(44,66,1,0)$ | $(3,6,0,0)$ |
| $(9,4,2)$ | $(29,162,20,0)$ | $(0,20,5,0)$ |
| $(9,3,3)$ | $(12,79,20,0)$ | $(0,6,6,0)$ |
| $(8,6,1)$ | $(28,48,1,0)$ | $(2,4,0,0)$ |
| $(8,5,2)$ | $(24,140,28,0)$ | $(0,13,7,0)$ |
| $(8,4,3)$ | $(13,123,46,1)$ | $(0,5,13,1)$ |
| $(7,7,1)$ | $(10,17,0,0)$ | $(1,2,0,0)$ |
| $(7,6,2)$ | $(13,82,18,0)$ | $(0,7,5,0)$ |
| $(7,5,3)$ | $(11,99,52,1)$ | $(0,3,17,1)$ |
| $(7,4,4)$ | $(3,52,31,1)$ | $(0,2,10,1)$ |
| $(6,6,3)$ | $(3,40,24,0)$ | $(0,2,9,0)$ |
| $(6,5,4)$ | $(3,37,34,1)$ | $(0,0,14,1)$ |
| $(5,5,5)$ | $(1,4,7,0)$ | $(0,0,4,0)$ |

### The final symplectic column

At flavour highest weight $(7,5,3)$ the spin-four boundary has a minor of order $36639$ with determinant $58$ modulo $251$. Literal variation reproduces all $36639\cdot36895=1351795905$ entries. The adjacent boundary minors give the upper bounds at spin labels four and three,

$$
60833-24194-36639=0,\qquad 66796-36639-30058=99.
$$

Adjoining $99$ integral closed proper products to the spin-four boundary gives a minor of order $36639+99=36738$. A left solve and a right solve both give Schur-complement determinant $209$ and joint determinant $58\cdot209\equiv74\pmod{251}$. Hence all $99$ products are independent modulo the full rational boundary. Restriction to the colour Cartan has rank $97$ on their $14181$ integral monomial coefficients. The coefficient minor has determinant $413605$ modulo $1000003$, and two independent integral relations vanish on every monomial. Those relations contribute $2\cdot27=54$ ordinary classes in the kernel. [Boundary and product witnesses](data/middle-Sp3-7-5-3.zip) · [Independent Cartan calculation](review_product_restriction.py)

Across all $27$ highest weights, every symplectic kernel class lies at spin label three. In decreasing first row the contributing diagrams are $(9,3,3)$, $(8,4,3)$, $(7,5,3)$, $(7,4,4)$ and $(6,5,4)$. Their multiplicities and flavour dimensions give

$$
1\cdot28+2\cdot35+2\cdot27+1\cdot10+1\cdot8=170=86209-86039.
$$

Including every ordinary flavour weight, the total cochain dimensions, boundary ranks and cohomology dimensions satisfy

$$
45649529-2\cdot22740140=169249\quad (Sp(3)),\qquad
12056734-2\cdot6017404=21926\quad (G_2).
$$

All $171+170$ nonempty blocks are classified. Every surviving representative is a product of universal positive-degree cycles. Its word expression lifts to stable rank, so the fortuitous quotient and the quotient by proper products vanish separately in every block. [Symplectic ranks by weight and spin](data/complete-Sp3.json) · [Exceptional ranks by weight and spin](data/complete-G2.json) · [Seven-letter character and rank check](complete_level.py) · [Independent symplectic restriction](data/restriction-Sp3.json)

~~~sh
python -B middle_spins.py --repository "$production" --libraries "$scratch/lib" data/middle-Sp3-7-5-3.zip
python -B review_product_restriction.py --repository "$production" data/middle-Sp3-7-5-3.zip
python -B restriction_spectrum.py --repository "$production" --group Sp3 --all-spins --verify data/restriction-Sp3.json
for g in Sp3 G2
do
    python -B complete_level.py --repository "$production" --group "$g" --verify "data/complete-$g.json"
done
~~~

### The symplectic column at (6,5,4)

At spin label four the outgoing minor of order $31125$ has determinant $115$ modulo $251$. Literal variation reproduces $976733625$ evaluation coordinates. At spin labels four and three the cohomology dimensions are bounded above by

$$
54839-23714-31125=0,\qquad 54311-23149-31125=37.
$$

Appending 37 closed proper products to the incoming spin-three boundaries gives a joint minor of order $31162$ and determinant $207$ modulo $251$. This attains the upper bound over the rationals. On the colour Cartan, the integral coefficient matrix on 13992 monomials has rank 36. Its selected minor has determinant $707851$ modulo $1000003$. Replacing one product by the primitive integral kernel relation gives determinant $171$ modulo $251$ before restriction. The single kernel copy therefore contributes $2\cdot2\cdot4/2=8$ ordinary cohomology classes. [Boundary, products and integral relation](data/middle-Sp3-6-5-4.zip) · [Independent factorwise restriction](review_product_restriction.py)

### The final exceptional columns

In each entry subtract the outgoing and incoming $Q_0$ ranks from the indicated cochain dimension. The last column records the number of independent proper products at $2J=3$.

| $G_2$ highest weight | $2J=2$ | $2J=3$ | $2J=4$ | Products |
|---|---:|---:|---:|---:|
| $(7,5,3)$ | $9294-2569-6725=0$ | $16533-6725-9805=3$ | $17566-9805-7761=0$ | 3 |
| $(7,4,4)$ | $5627-1449-4178=0$ | $10141-4178-5961=2$ | $10775-5961-4814=0$ | 2 |
| $(6,5,4)$ | $6777-1712-5065=0$ | $13186-5065-8121=0$ | $15608-8121-7487=0$ | 0 |

The incoming spin-three minors have determinants $7,141,17$ modulo $251$ in the displayed order. Appending the three and two product rows gives determinants $75,46$ modulo $251$. The exact cochain counts therefore bound the cohomology by the constructed product dimensions in all three columns. [$(7,5,3)$](data/middle-G2-7-5-3.zip) · [$(7,4,4)$](data/middle-G2-7-4-4.zip) · [$(6,5,4)$](data/middle-G2-6-5-4.zip)

Summing the 27 exceptional highest weights with their flavour characters gives

$$
8431+10759+2656+80=21926
$$

at $2J=1,3,5,7$. The quotient by proper products vanishes in every block. Interlacing patterns and Weyl alternation give the same multiplicity for each of the 136 ordinary flavour weights in every row. All 21 available direct ordinary-weight columns and the twelve archived signed indices agree. [Full character](data/flavour-spectrum-G2.json) · [Independent flavour reconstructions](flavour_spectrum.py)

At symplectic highest weights $(7,4,4)$ and $(5,5,5)$ the spin-one calculations give $8717-1089-7625=3$ and $2276-415-1860=1$. The incoming minors have determinants $82,170$ modulo $251$. The Cartan coefficient minors of the three products and the single product have determinants $336666,73728$ modulo $1000003$. [Three products](data/first-spin-Sp3-7-4-4.zip) · [Singlet product](data/first-spin-Sp3-5-5-5.zip)

### Two further symplectic blocks

At highest weight $(8,5,2)$ and $2J=1$, the native cochain dimension, outgoing rank and incoming rank give $11045-1755-9266=24$. The incoming minor has determinant $225$ modulo $251$. The 24 proper products have Cartan coefficient determinant $642445$ modulo $1000003$, so they span this cohomology. [Boundary and product witnesses](data/first-spin-Sp3-8-5-2.zip)

At $(7,6,2)$ and $2J=2$, the outgoing minor of order $7232$ and the incoming minor of order $15085$ have determinants $101$ and $27$ modulo $251$. Since $22317-7232-15085=0$, this rational cohomology vanishes. The literal variations reproduce $228281305$ entries of the incoming boundary. [Outgoing minor](data/first-spin-Sp3-7-6-2.zip) · [Incoming minor](data/middle-Sp3-7-6-2.zip)

### Four symplectic boundary calculations

At level 30, subtract the two adjacent classical differential ranks from the cochain dimension at the indicated flavour highest weight. Each displayed boundary determinant is reduced modulo $251$. The scalar outgoing rank at $(6,6,3)$ equals the scalar cochain dimension by the [scalar boundary proof](README.md).

| Highest weight | $2J$ | Cohomology multiplicity | Outgoing and incoming determinants |
|---|---:|---|---|
| $(8,5,2)$ | 2 | $27099-9266-17833=0$ | $225,\ 232$ |
| $(7,6,2)$ | 3 | $31381-15085-16214=82$ | $27,\ 118$ |
| $(6,6,3)$ | 1 | $7358-973-6382=3$ | scalar proof, $129$ |
| $(5,5,5)$ | 2 | $6499-1860-4639=0$ | $170,\ 15$ |

At $(7,6,2)$ the 82 closed proper products have Cartan coefficient determinant $288926$ modulo $1000003$. At $(6,6,3)$ the three products give $326671$ in the same field. Classical boundaries vanish on commuting Cartan inputs. The integral products therefore attain both rational upper bounds. Including flavour multiplicities gives $82\cdot35+3\cdot10=2900$ classes in these two blocks. [$(8,5,2)$](data/middle-Sp3-8-5-2.zip) · [$(7,6,2)$](data/middle-Sp3-7-6-2.zip) · [$(6,6,3)$](data/first-spin-Sp3-6-6-3.zip) · [$(5,5,5)$](data/middle-Sp3-5-5-5.zip)

~~~sh
for weight in 8-5-2 7-6-2 5-5-5
do
    python -B middle_spins.py --repository "$production" --libraries "$scratch/lib" \
        "data/middle-Sp3-$weight.zip"
done
python -B first_spin.py --repository "$production" --libraries "$scratch/lib" \
    replay data/first-spin-Sp3-6-6-3.zip
~~~

### Spin three at $(8,5,2)$ and spin five at $(5,5,5)$

The two pairs of outgoing and incoming boundary minors have determinants $(232,39)$ and $(217,8)$ modulo $251$. Their rational cohomology multiplicities are

$$
35514-17833-17541=140,\qquad 9089-6225-2857=7 .
$$

The corresponding Cartan coefficient determinants are $465035$ and $328922$ modulo $1000003$. Both upper bounds are attained by proper products. For the seven singlets, the joint noncommuting minor of the incoming boundary and products has determinant $112$ modulo $251$. [$(8,5,2)$](data/middle-Sp3-8-5-2.zip) · [$(5,5,5)$](data/highest-Sp3-5-5-5.zip) · [Singlet product representatives](data/native-products-Sp3-5-5-5.json)

### The completed symplectic column at $(8,5,2)$

| Flavour highest weight | $2J$ | Cochain dimension minus adjacent ranks | Proper-product determinant modulo $1000003$ |
|---|---:|---|---:|
| $(8,5,2)$ | 4 | $26522-17541-8981=0$ | |
| $(8,5,2)$ | 5 | $11283-8981-2274=28$ | $430502$ |
| $(6,6,3)$ | 5 | $18614-13308-5282=24$ | $939522$ |
| $(6,5,4)$ | 1 | $10665-1457-9205=3$ | $555113$ |

The spin-five boundary minors at $(8,5,2)$ and $(6,6,3)$ have determinants $37$ and $133$ modulo $251$. The spin-two boundary at $(6,5,4)$ has determinant $140$ in the same field. The proper products attain all three positive bounds. The complete $(8,5,2)$ column has multiplicities $24,140,28$ at $2J=1,3,5$, with zero at every other spin. [$(8,5,2)$ fifth boundary](data/highest-Sp3-8-5-2.zip) · [$(8,5,2)$ middle boundaries](data/middle-Sp3-8-5-2.zip) · [$(6,6,3)$](data/highest-Sp3-6-6-3.zip) · [$(6,5,4)$](data/first-spin-Sp3-6-5-4.zip)

### The symplectic flavour singlet

| Highest weight | $2J$ | Cochain dimension minus adjacent ranks | Proper-product determinant modulo $1000003$ |
|---|---:|---|---:|
| $(8,4,3)$ | 1 | $12296-1894-10389=13$ | $661076$ |
| $(5,5,5)$ | 3 | $11829-4639-7186=4$ | $704654$ |
| $(5,5,5)$ | 4 | $13411-7186-6225=0$ | |

The spin-two boundary minor at $(8,4,3)$ has determinant $102$ modulo $251$. At $(5,5,5)$ the spin-three, four and five determinants are $15,158,217$ in the same field. The independent proper products attain the remaining dimensions. The complete level-30 flavour singlet has one class at $2J=1$, four at $2J=3$ and seven at $2J=5$. Every other spin vanishes. [$(8,4,3)$ witnesses](data/first-spin-Sp3-8-4-3.zip) · [Singlet middle boundaries and four products](data/middle-Sp3-5-5-5.zip) · [Singlet fifth boundary](data/highest-Sp3-5-5-5.zip)

### Completion of the symplectic spin-one row

At level 30 the last spin-one block has flavour highest weight $(7,5,3)$. The scalar boundary has rank $2522$, and the spin-two boundary contains a minor of order $13433$ with determinant $72$ modulo $251$. The eleven proper products have Cartan coefficient determinant $791419$ modulo $1000003$.

| Highest weight | $2J$ | Cochain dimension minus outgoing and incoming ranks | Proper-product determinant modulo $1000003$ |
|---|---:|---:|---:|
| $(7,5,3)$ | 1 | $15966-2522-13433=11$ | $791419$ |
| $(7,6,2)$ | 4 | $25637-16214-9423=0$ | |
| $(7,6,2)$ | 5 | $12441-9423-3000=18$ | $697495$ |
| $(7,4,4)$ | 2 | $26178-7625-18553=0$ | |
| $(7,4,4)$ | 5 | $21098-15083-5984=31$ | $927793$ |

This completes the $(7,6,2)$ column. Its multiplicities at $2J=1,3,5$ are $13,82,18$, with zero at all other spins. The fifth boundary determinants for $(7,6,2)$ and $(7,4,4)$ are $123$ and $31$ modulo $251$. [Spin-one witnesses](data/first-spin-Sp3-7-5-3.zip) · [$(7,6,2)$ fifth boundary](data/highest-Sp3-7-6-2.zip) · [$(7,4,4)$ third boundary](data/middle-Sp3-7-4-4.zip) · [$(7,4,4)$ fifth boundary](data/highest-Sp3-7-4-4.zip)

### The symplectic second-spin block at (6,6,3)

At flavour highest weight $(6,6,3)$ and spin label $2J=2$ the symplectic cochain space has dimension $21835$. The outgoing and incoming minors have orders $6382$ and $15453$ and determinants $129$ and $205$ modulo $251$. The incoming image lies in the outgoing kernel by $Q_0^2=0$. Both rational rank bounds are equalities because

$$
21835-6382-15453=0.
$$

The classical cohomology and both its fortuitous and proper-product quotients vanish in this block. [Outgoing boundary](data/first-spin-Sp3-6-6-3.zip) · [Incoming boundary](data/middle-Sp3-6-6-3.zip)

### The symplectic fifth-spin block at (8,4,3)

At flavour highest weight $(8,4,3)$ and spin label $2J=5$, the independent outgoing and incoming minors have determinants $210$ and $96$ modulo $251$. The $46$ closed proper products have Cartan coefficient determinant $166962$ modulo $1000003$. The lower and upper bounds coincide over the rationals,

$$
46=16238-12789-3403 .
$$

Every class in this block is a proper product, and its Cartan restriction has zero kernel. [Adjacent native ranks and Cartan products](data/highest-Sp3-8-4-3.zip) · [Native product witnesses](data/native-products-Sp3-8-4-3.json)

### The complete symplectic column at (6,6,3)

The incoming spin-four minor at spin three has order $19254$ and determinant $72$ modulo $251$. Its literal reconstruction checks $19254\cdot19510=375645540$ coordinates. The consecutive dimensions are

$$
34747-15453-19254=40,\qquad 32562-19254-13308=0.
$$

Forty highest-weight proper products have Cartan coefficient determinant $485923$ modulo $1000003$. The multiplicities in the complete column are $3,40,24$ at $2J=1,3,5$. All other spin labels give zero. [Spin-three and spin-four boundaries and products](data/middle-Sp3-6-6-3.zip) · [Fifth boundary](data/highest-Sp3-6-6-3.zip)

### The complete symplectic column at (8,4,3)

| Highest weight | Spin label | Cochain dimension minus adjacent ranks | Boundary determinants modulo 251 |
|---|---:|---|---|
| $(8,4,3)$ | 2 | $32063-10389-21674=0$ | $102,218$ |
| $(8,4,3)$ | 3 | $45014-21674-23217=123$ | $218,177$ |
| $(8,4,3)$ | 4 | $36006-23217-12789=0$ | $177,210$ |
| $(7,5,3)$ | 5 | $32578-24194-8332=52$ | $155,231$ |

At $(8,4,3)$ the joint minor of the incoming boundary and the 123 proper products has determinant $101$ modulo $251$. The full Cartan coefficient matrix of these products has rational rank $121$. Replacing the indicated product rows by the two integral Cartan relations gives noncommuting determinants $31,64$ modulo $251$. Each copy of the $(8,4,3)$ flavour representation has dimension $5\cdot2\cdot7/2=35$, so the spin-three kernel on restriction has dimension $2\cdot35=70$ in this column. At $(7,5,3)$ the 52 spin-five products have Cartan coefficient determinant $682416$ modulo $1000003$. [Complete middle boundaries and the two relations](data/middle-Sp3-8-4-3.zip) · [Spin-five minor and products](data/highest-Sp3-7-5-3.zip)

### The complete symplectic column at (7,4,4)

At spin labels $2J=3,4$, the adjacent boundary ranks give

$$
41046-18553-22441=52,\qquad 37524-22441-15083=0.
$$

The three boundary minors have determinants $225,117,31$ modulo $251$. The literal spin-four reconstruction checks all $22441\cdot22697=509343377$ entries of the evaluation frame. Adjoining 52 closed proper products to the complete incoming boundary gives determinant $152$ modulo $251$. Their Cartan restriction has rank $51$, certified by determinant $78571$ modulo $1000003$ and an integral relation across all $13119$ coefficient columns. Replacing one native product by that relation gives determinant $83$ modulo $251$. The spin-three Cartan kernel is one copy of the $(7,4,4)$ flavour representation, of dimension $4\cdot1\cdot5/2=10$. The complete column has multiplicities $3,52,31,1$ at $2J=1,3,5,7$ and zero at every other spin. [Spin-three and spin-four certificates](data/middle-Sp3-7-4-4.zip) · [Spin-five boundary and products](data/highest-Sp3-7-4-4.zip)

### The symplectic spin-two block at (7,5,3)

At flavour highest weight $(7,5,3)$ the outgoing and incoming classical differentials have minors of orders $13433$ and $30058$, with determinants $72$ and $37$ modulo $251$. Nilpotence bounds the sum of their rational ranks by the cochain dimension. The two minors attain that bound, so both ranks are exact and the spin-two cohomology vanishes.

$$
43491-13433-30058=0.
$$

The incoming calculation expands $30058$ highest-weight sources, checks $60116$ flavour-root equations and reconstructs all $30058\cdot30106=904926148$ entries in the evaluation matrix. [Outgoing differential](data/first-spin-Sp3-7-5-3.zip) · [Incoming differential](data/middle-Sp3-7-5-3.zip)

### Complete symplectic cohomology at spin label five

At level $30$ and highest weight $(6,5,4)$, the outgoing classical boundary minor has order $23714$ and determinant $66$ modulo $251$. The incoming minor has order $10380$ and determinant $53$ at the same prime. On traceless Cartan fields, $34$ closed proper products have coefficient determinant $986954$ modulo $1000003$. Every classical boundary restricts to zero. Hence the upper and lower bounds over the rationals coincide,

$$
34128-23714-10380=34.
$$

This supplies the last spin-five highest weight. Across all $27$ highest weights, the nonzero cohomology multiplicities agree individually with the independently computed Cartan character of the proper products. Expanding the flavour representations over all $136$ ordinary weights gives dimension $9371$. Restriction to the $53040$-dimensional Cartan space has rank $9371$, kernel dimension $0$ and cokernel dimension $53040-9371=43669$. [Boundary minor and product representatives](data/highest-Sp3-6-5-4.zip) · [Integral proper-product character](data/product-character-Sp3-5.json) · [Restriction in each flavour representation](data/restriction-Sp3-5.json)

~~~sh
python -B restriction_spectrum.py --repository "$production" --group Sp3 --spin 5 --verify data/restriction-Sp3-5.json
~~~

### The complete symplectic row at spin label two

At level $30$, the last unresolved $2J=2$ highest weight is $(6,5,4)$. The outgoing and incoming minors have orders $9205$ and $23149$, with determinants $140$ and $175$ modulo $251$. The integral differential squares to zero. The sum of these two rational rank lower bounds exhausts the cochain dimension,

$$
32354-9205-23149=0.
$$

The independent spin-three replay expands the native differential and checks all $23149$ highest-weight sources, $46298$ root equations and $23149\cdot23197=536987353$ evaluation entries. Across the $27$ highest weights there are $24$ nonempty spin-two blocks with total highest-weight cochain dimension $275811$. Their cohomology vanishes. Flavour interlacing and Weyl alternation give zero in each of the $136$ ordinary weights. [Outgoing minor](data/first-spin-Sp3-6-5-4.zip) · [Incoming minor and independent replay](data/middle-Sp3-6-5-4.zip) · [Ordinary character](data/flavour-spectrum-Sp3.json)

~~~sh
python -B middle_spins.py --repository "$production" --libraries "$scratch/lib" data/middle-Sp3-6-5-4.zip
python -B flavour_spectrum.py --repository "$production" --group Sp3 --verify data/flavour-spectrum-Sp3.json
~~~

## Calculation

For ordinary weight $(x,y,z)$, an irreducible polynomial flavour representation of highest weight $(a,b,c)$ contributes once for each integer $p$ satisfying

$$
a\ge p\ge b\ge x+y-p\ge c,\qquad p\ge x\ge x+y-p .
$$

These are the interlacing conditions for restriction to two and then one flavour. Applying them separately at every spin and fermion number gives the exact cochain dimensions. The independent calculation uses the Weyl character formula and the archived unsigned cochain counts. [Ordinary weights and Cartan products](three_flavour_products.py) · [Independent character and trace calculation](review_three.py)

The closed factors are the native symmetrized scalar traces $u_n$, the traceless one-fermion components $v_n$ and the mixed field-strength and two-fermion components $w_n$ for $n=2,4,6$. Each factor is checked against the unreduced symbolic $Q_0$. On a common Cartan all classical boundaries vanish. An integral Cartan substitution gives the even letters ordinary coordinates and the odd letters exterior generators. A nonzero minor of the proper products at prime $1000003$ gives the same lower bound over the rationals.

For the opposite bound, insert the native noncommuting Lie matrices and apply $Q_0$ to actual trace sources of the specified charge. All target fermion degrees occupy distinct column blocks of a single evaluation matrix. In particular both terms in the variation of a source containing the field strength and a matter fermion contribute to the same source row. If the two adjacent minor orders and the proper-product minor order sum to the complete cochain dimension, all three ranks are exact over the rationals. This argument includes finite-colour identities and any exceptional invariant outside the trial trace span. [Native boundary construction](three_flavours.py)

At ordinary weight $(10,4,1)$ the symplectic cochains have dimensions $1118,5579,7798,5799,2188,263$. The successive boundary ranks are $1118,4084,3714,1925,263$. Thus

$$
5579-1118-4084=377,\qquad
7798-4084-3714=0,\qquad
5799-3714-1925=160 .
$$

At ordinary weight $(10,3,2)$ the exceptional cochains have dimensions $505,2700,4588,3944,1680,286$. The boundary ranks are $505,2118,2470,1397,283$. The three nonzero cohomology dimensions are

$$
2700-505-2118=77,\qquad
3944-2470-1397=77,\qquad
286-283=3 .
$$

Multiplication by the three-flavour Weyl denominator recovers the highest weights in the table. The proper-product subspace is invariant under flavour rotation, and the alternation uses only complete ordinary weights. Including the earlier two-flavour results, this calculation covers 67 of 171 nonempty symplectic blocks and 90 of 170 exceptional blocks. The earlier exceptional singlet is recorded separately in the [native calculation](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/bmn_rank_certificates_20261117). [Charge inventory](three_flavour_inventory.py)

## Three further ordinary weights

The three additional ordinary weights below use the complete scalar vanishing proof for the first incoming rank. The remaining ranks are certified by noncommuting native minors and independently expanded symbolic variations. Each list of ranks starts with the map from spin one to spin zero. The last column lists the independent proper products at spin labels one, three and five.

| Group | Ordinary weight | Successive boundary ranks | Proper-product dimensions |
|---|---|---|---|
| $Sp(3)$ | $(10,3,2)$ | $2215,8421,8735,4423,781$ | $574,419,9$ |
| $Sp(3)$ | $(9,5,1)$ | $2087,8162,9143,6060,1619,145$ | $458,231,1$ |
| $G_2$ | $(9,4,2)$ | $1047,4924,7270,5566,1958,275$ | $91,113,8$ |

For example, the exceptional ordinary weight has

$$
6062-1047-4924=91,\qquad
12949-7270-5566=113,\qquad
2241-1958-275=8 .
$$

The independent calculations reproduce 618906183 joint boundary coordinates across the three columns. Signed Weyl alternation on the certified ordinary cohomology gives the highest weights in the first table. [Symplectic $(10,3,2)$](data/column-Sp3-10-3-2.zip) · [Symplectic $(9,5,1)$](data/column-Sp3-9-5-1.zip) · [Exceptional $(9,4,2)$](data/column-G2-9-4-2.zip)

## Exceptional ordinary weight $(8,5,2)$

The native boundary ranks from spin one through seven are $1697,8457,14215,12935,6025,1383,100$. The only nonzero cohomology dimensions are

$$
10254-1697-8457=100,\qquad 27286-14215-12935=136,\qquad 7423-6025-1383=15 .
$$

Cartan minors of proper products attain each bound. Weyl alternation gives highest-weight multiplicities $0,13,7$ at spins one, three and five. [Complete native column and independent boundary checks](data/column-G2-8-5-2.zip)

## Direct symplectic highest weights

At $(7,7,1)$ the symplectic cochain dimensions at $2J=0,1,2,3,4,5,6$ are $347,1721,3666,4621,3456,1434,310$. The scalar proof fixes the first outgoing rank at 347. The four consecutive outgoing minors from spin two through five have orders $1364,2302,2302,1154$ and determinants $162,49,81,183$ modulo 251. The incoming rank at spin five is 280. Applying both flavour raising operators to every selected source over the integers gives zero. Independent symbolic variations reproduce $1149853261$ literal trace values. Hence the cohomology bounds from spins one to five are

$$
\begin{aligned}
1721-347-1364&=10, &3666-1364-2302&=0,\\
4621-2302-2302&=17, &3456-2302-1154&=0,\\
1434-1154-280&=0 .
\end{aligned}
$$

For each positive bound, take integral linear combinations of proper closed products and expand them as native graded multitraces. Both simple raising operators annihilate each combination exactly. Restriction to commuting colour variables and exterior fermion coordinates gives identical integral polynomial coefficients before and after expanding the products. The selected coefficient minors have determinants $174911$ and $301395$ modulo $1000003$ at spins one and three. They attain both upper bounds. [Full $(7,7,1)$ certificates](data/highest-Sp3-7-7-1.zip) · [Integral products](highest_product_minor.py)

At spin five this calculation also gives $2403-407-1995=1$ at $(8,6,1)$ and $2957-274-2663=20$ at $(9,3,3)$. The corresponding product minors have determinants $991363$ and $660453$ modulo $1000003$. At $(8,6,1)$ the spin-four group vanishes since $6758-1995-4763=0$. The cohomology in each of these blocks is generated entirely by proper products. [$(8,6,1)$ certificates](data/highest-Sp3-8-6-1.zip) · [$(9,3,3)$ certificates](data/highest-Sp3-9-3-3.zip)

At $(8,6,1)$ the spin-three calculation gives $10109-4763-5298=48$. At symplectic $(9,4,2)$ and exceptional $(7,6,2)$ the spin-five calculations give $3909-542-3347=20$ and $4159-1158-2996=5$. The three integral proper-product minors have determinants $289332$, $8096$ and $32343$ modulo $1000003$, respectively. [Symplectic $(8,6,1)$](data/highest-Sp3-8-6-1.zip) · [Symplectic $(9,4,2)$](data/highest-Sp3-9-4-2.zip) · [Exceptional $(7,6,2)$](data/highest-G2-7-6-2.zip)

The two lowest remaining symplectic spins at $(8,6,1)$ give $8406-5298-3108=0$ and $3783-3108-647=28$. The outgoing spin-two minor has determinant $203$ modulo $251$. The 28 integral spin-one products have coefficient determinant $732942$ modulo $1000003$. At exceptional $(8,4,3)$ the spin-five cohomology has dimension $5532-1319-4200=13$, attained by a proper-product minor of determinant $960842$ modulo $1000003$. [Complete symplectic column](data/highest-Sp3-8-6-1.zip) · [Exceptional spin-five certificate](data/highest-G2-8-4-3.zip)

## Adjacent highest-weight minors

For $G_2$ at $(6,6,3)$ the outgoing ranks at $2J=2,3$ are $1203,3467$. Their determinants are $51,72$ modulo $251$. Literal expansion of the $3467$ spin-three sources reproduces all $12186505$ joint coordinates. At $2J=5$ the incoming and outgoing minors have orders $2017,4179$. Hence

$$
4670-1203-3467=0,\qquad 6205-2017-4179=9 .
$$

Nine proper products extend the full spin-five boundary to a minor of determinant $144$ modulo $251$. Cartan restriction has rank seven on their span. [Spin-two and spin-three boundaries](data/middle-G2-6-6-3.zip) · [Spin-five calculation](data/highest-G2-6-6-3.zip) · [Nine integral product representatives](data/native-products-G2-6-6-3.json)

For $Sp(3)$ at $(9,3,3)$ the scalar cochain dimension is $941$. An incoming spin-two minor of order $3739$ has determinant $24$ modulo $251$. The spin-one cohomology has dimension $4692-941-3739=12$. Twelve integral proper products attain this dimension with coefficient determinant $819177$ modulo $1000003$. [Spin-one certificate](data/first-spin-Sp3-9-3-3.zip)

### The complete exceptional columns at $(6,6,3)$ and $(7,6,2)$

At $(6,6,3)$ the spin-four image has rank $5072$. Its minor has determinant $42$ modulo $251$. At spins three and four this gives

$$
8541-3467-5072=2,\qquad 9251-5072-4179=0 .
$$

Appending two closed proper products to the $5072$ boundary rows gives a minor of determinant $60$ modulo $251$. The complete column has two classes at spin three and nine at spin five. [Middle-spin minors](data/middle-G2-6-6-3.zip) · [Spin-five products](data/native-products-G2-6-6-3.json)

At ordinary weight $(7,6,2)$ the successive outgoing ranks, starting at spin one, are $2139,11043,19735,19379,10114,2826,333,12$. The independent variation reproduces $1250708642$ matrix entries. Proper products attain all three positive dimensions

$$
13287-2139-11043=105,\quad 39263-19735-19379=149,\quad
12960-10114-2826=20 .
$$

Subtracting the complete higher-weight characters gives multiplicities $0,7,5$ at highest weight $(7,6,2)$ and spins one, three and five. [Ordinary-weight archive](data/column-G2-7-6-2.zip) · [Character subtraction](three_flavour_inventory.py)

At spin two the additional exceptional weights $(7,4,4),(8,4,3)$ and the symplectic weight $(9,3,3)$ have

$$
5627-1449-4178=0,\qquad 7139-2070-5069=0,\qquad 10123-3739-6384=0 .
$$

Their spin-three determinants are $214,119,17$ modulo $251$. At symplectic weight $(9,4,2)$ the spin-one multiplicity is $7675-1225-6421=29$. The $29$ proper products have Cartan coefficient determinant $258911$ modulo $1000003$. [Exceptional $(7,4,4)$](data/middle-G2-7-4-4.zip) · [Exceptional $(8,4,3)$](data/middle-G2-8-4-3.zip) · [Symplectic $(9,3,3)$](data/middle-Sp3-9-3-3.zip) · [Symplectic $(9,4,2)$](data/first-spin-Sp3-9-4-2.zip)

### Three complete columns at spins two through four

The following differences subtract the two adjacent native differential ranks from the cochain dimension at the indicated flavour highest weight. The last column gives the rank of the spin-three classes after restriction to the colour Cartan.

| Group and highest weight | $2J=2$ | $2J=3$ | $2J=4$ | Cartan rank at $2J=3$ |
|---|---:|---:|---:|---:|
| $G_2$, $(8,4,3)$ | $7139-2070-5069=0$ | $11489-5069-6415=5$ | $10615-6415-4200=0$ | $3$ |
| $Sp(3)$, $(9,3,3)$ | $10123-3739-6384=0$ | $12533-6384-6070=79$ | $8733-6070-2663=0$ | $78$ |
| $Sp(3)$, $(9,4,2)$ | $17452-6421-11031=0$ | $20055-11031-8862=162$ | $12209-8862-3347=0$ | $162$ |

Appending the five exceptional cycles to the $6415$ incoming boundaries gives determinant $58$ modulo $251$. Appending the $79$ symplectic cycles to the $6070$ incoming boundaries gives determinant $83$ modulo $251$. At $(9,4,2)$ the $162$ integral products already have Cartan coefficient determinant $572312$ modulo $1000003$. These lower bounds attain the three cohomology dimensions. Including the previously resolved spins, the complete exceptional column has multiplicities $5,13,1$ at spins $3,5,7$. The two symplectic columns have multiplicities $12,79,20$ and $29,162,20$ at spins $1,3,5$. [Exceptional archive](data/middle-G2-8-4-3.zip) · [Symplectic $(9,3,3)$](data/middle-Sp3-9-3-3.zip) · [Symplectic $(9,4,2)$](data/middle-Sp3-9-4-2.zip)

On the five exceptional products the full integral restriction matrix has $434$ monomial columns and rank three. Its two independent relations give noncommuting replacement determinants $20$ and $97$ modulo $251$. On the $79$ symplectic products the restriction matrix has $7626$ monomial columns and rank $78$. Its relation gives replacement determinant $67$ modulo $251$. Including flavour multiplicities, these spin-three restriction kernels contribute $2(5\cdot2\cdot7/2)=70$ exceptional classes and $1(7\cdot1\cdot8/2)=28$ symplectic classes. [Integral relations and factorwise rank check](review_product_restriction.py)

At symplectic highest weight $(7,6,2)$ the spin-one dimension is $8516-1271-7232=13$. The spin-two boundary and the thirteen Cartan products have determinants $101$ modulo $251$ and $661076$ modulo $1000003$, respectively. [Boundary and product certificates](data/first-spin-Sp3-7-6-2.zip)

## Exceptional spin-one highest weights

At $2J=1$ the outgoing rank at each flavour highest weight equals its full scalar cochain dimension, by [scalar vanishing](BALANCED.md#explicit-scalar-primitives). The following incoming minors use $2J=2$ sources. The last column gives the determinant modulo 251.

| Flavour highest weight | Spin-one cochains | Outgoing rank | Incoming rank | Determinant |
|---|---:|---:|---:|---:|
| $(7,4,4)$ | 1615 | 166 | 1449 | 139 |
| $(8,4,3)$ | 2390 | 320 | 2070 | 156 |
| $(6,5,4)$ | 1942 | 230 | 1712 | 103 |
| $(7,5,3)$ | 3010 | 441 | 2569 | 171 |
| $(7,6,2)$ | 1650 | 215 | 1435 | 231 |
| $(6,6,3)$ | 1354 | 151 | 1203 | 51 |

$$
\begin{aligned}
1615-166-1449&=0, &2390-320-2070&=0,\\
1942-230-1712&=0, &3010-441-2569&=0,\\
1650-215-1435&=0, &1354-151-1203&=0 .
\end{aligned}
$$

To construct the sources, fill each flavour column with its highest alternating tensor and pair the remaining scalar and fermion slots by the identity. Permute the slots among the traces, vary the resulting integral cochains with the native differential $Q_0$, and select independent rows. The verifier applies both flavour raising operators and $Q_0^2$ to every chosen source over the integers. It expands $Q_0$ before matrix substitution and recovers every entry in the six image rectangles. Each nonzero determinant gives a rational rank lower bound that exhausts the kernel at spin one. These six computations complete the 27 flavour positions at $2J=1$. [Construction](paired_sources.py) · [Literal variation](first_spin.py) · [$(7,4,4)$](data/first-spin-G2-7-4-4.zip) · [$(8,4,3)$](data/first-spin-G2-8-4-3.zip) · [$(6,5,4)$](data/first-spin-G2-6-5-4.zip) · [$(7,5,3)$](data/first-spin-G2-7-5-3.zip) · [$(7,6,2)$](data/first-spin-G2-7-6-2.zip) · [$(6,6,3)$](data/first-spin-G2-6-6-3.zip)

### The Cartan restriction image

At spin one there are thirteen scalar letters and one matter fermion. The rank-two Weyl representation of $G_2$ has two scalar matrices $I,-I$, four other rotations of traces $1,1,-1,-1$, and six traceless reflections. The contribution of each Weyl matrix $g$ to the dimension is $3\operatorname{Tr}(g)$ times the degree-thirteen coefficient of $\det(I-tg)^{-3}$. Averaging gives

$$
\binom{18}{5}+[t^{13}](1-t+t^2)^{-3}=8568+45=8613 ,
$$

where $[t^{13}]$ extracts the indicated coefficient. The scalar flavour diagrams are $(13-k,k,0)$ for $0\leq k\leq6$. Tensoring with the fermion adds two boxes in distinct rows. For each $k$ the Weyl multiplicity is the average of $\operatorname{Tr}(g)(\det g)^k\operatorname{Tr}(\operatorname{Sym}^{13-2k}g)$, giving $5,4,3,3,2,1,1$ in order. Direct alternating subtraction of the ordinary flavour weights gives the same 27 multiplicities. [Flavour characters and integral product minors](data/first-spin-G2-restriction.json)

At each of the fourteen positive Cartan multiplicities, the native proper-product minor attains the full cohomology dimension. The other thirteen highest weights have zero cohomology. Cartan restriction is therefore injective on the entire spin-one group. Only $(13,1,1)$ has Cartan multiplicity greater than the image, with nine and seven respectively. Its flavour representation has dimension $13\cdot1\cdot14/2=91$. The cohomology has dimension $8613-2\cdot91=8431$, and the cokernel consists of two copies of $(13,1,1)$.

For a Cartan letter, subscripts outside parentheses label its three diagonal coordinates of sum zero in the native seven-dimensional representation. Two representatives of the cokernel are the following Weyl sums, for $j=1,2$. The sum runs over coordinate permutations, and the factor two includes simultaneous sign reversal of all fourteen letters.

$$
2\sum_{\substack{\sigma\in S_3\\\mathrm{permutations}}}
\big((\phi_1)_{\sigma(2)}\big)^{12}
\left[
(\phi_1)_{\sigma(1)}(\psi_1)_{\sigma(j)}
+(\phi_2)_{\sigma(1)}(\psi_2)_{\sigma(j)}
+(\phi_3)_{\sigma(1)}(\psi_3)_{\sigma(j)}
\right].
$$

The three terms in brackets contract the scalar and dual fermion flavours. The twelve remaining first-flavour scalars are highest weight. Together with the seven restricted proper products, these polynomials have a coefficient minor of determinant $316432$ modulo $1000003$. Expanding the twelve signed Weyl matrices over the integers gives the same minor. [Construction](first_spin_restriction.py) · [Independent polynomial expansion](review_first_spin_restriction.py)

## Reproduction

The direct highest-weight driver rebuilds each native source minor, independently expands its differential and reconstructs the integral product witnesses. Use the same production checkout and prime-251 libraries as for the ordinary columns.

~~~sh
python -B highest_column.py --repository "$production" --libraries "$scratch/lib" \
    --archive data/highest-Sp3-7-7-1.zip
python -B middle_spins.py --repository "$production" --libraries "$scratch/lib" \
    data/middle-G2-6-6-3.zip
python -B review_product_restriction.py --repository "$production" \
    data/middle-G2-8-4-3.zip data/middle-Sp3-9-3-3.zip
python -B first_spin.py --repository "$production" --libraries "$scratch/lib" \
    replay data/first-spin-G2-7-4-4.zip
python -B first_spin_restriction.py --repository "$production" --out "$scratch/first-spin-restriction.json"
cmp "$scratch/first-spin-restriction.json" data/first-spin-G2-restriction.json
python -B review_first_spin_restriction.py --repository "$production" data/first-spin-G2-restriction.json
~~~

The exceptional $(9,3,3)$ column requires evaluation of proper products modulo the full incoming differential on noncommuting fields. Its spin-three Cartan restriction has a one-dimensional kernel. [Complete charge column and integral kernel](CARTAN_KERNEL.md)

Compile the two prime-251 libraries as in the [spin-seven calculation](SPIN_SEVEN.md#reproduction). For each archive the command regenerates every source selection from charge and probe settings, re-evaluates each independent minor and compares every packet byte for byte.

The evaluator contracts the last letter of a trace directly with the preceding matrix. At prime $251$ every matrix entry is first reduced to $0,\ldots,250$. For at most nine exterior slots, each diagonal entry accumulates at most $7\binom{9}{4}250^2=55125000$ in absolute value. Reduction of each diagonal entry before tracing keeps the complete native calculation within signed 32-bit arithmetic. To use this version, build the two additional libraries from the evaluator in this checkout. The control compares both coefficient widths, symbolic expansion of the differential and independent NumPy trace products.

~~~sh
evaluator="../../algorithms/bmn_rank_certificates_20261117/runtime/work/sp3-native.nosync"
for n in 6 7
do
    c++ -O3 -std=c++17 -fPIC -shared -DTRACE_FRAME_PRIME=251 -DTRACE_FRAME_MATRIX_SIZE="$n" \
        -DTRACE_FRAME_NARROW "$evaluator/bmn_derivation_rank_v1.cpp" \
        -o "$scratch/lib/bmn_derivation_rank_v1_d${n}_p251_i32.dylib"
done
python -B check_trace_precision.py --repository "$production" --libraries "$scratch/lib" > "$scratch/trace-precision.json"
cmp "$scratch/trace-precision.json" data/trace-precision.json
~~~

~~~sh
for packet in data/column-*.zip
do
    python -B replay_column.py --repository "$production" --libraries "$scratch/lib" \
        --archive "$packet" --scratch "$scratch/$(basename "$packet" .zip)"
done
~~~

### Earlier ordinary-weight archives

Set the native checkout and compile the two libraries as in [the two-flavour reproduction](README.md#reproduction). Each archive contains the ordinary-weight source words, graded evaluation specifications, full-rectangle hashes, named proper products, nonzero minor determinants and the independent review. The reviewer expands the commutators symbolically before matrix multiplication, checks $Q_0^2$ on every selected source, and evaluates the Cartan products by antisymmetrizing their ordered odd coordinates. It reproduces 51214361 symplectic and 132835351 exceptional boundary entries. [Symplectic certificates](data/three-Sp3.zip) · [Exceptional certificates](data/three-G2.zip)

~~~sh
for g in Sp3 G2
do
    dir="$scratch/three-$g"
    mkdir -p "$dir/native" "$dir/published"
    unzip -q "data/three-$g.zip" -d "$dir/published"
    unzip -p "data/$g.zip" characters.json > "$dir/characters.json"
    for packet in "$dir/published/"[0-9]*.json
    do
        set -- $(python -c 'import json,sys; print(*json.load(open(sys.argv[1]))["weight"])' "$packet")
        python -B three_flavours.py --repository "$production" --libraries "$scratch/lib" \
            --characters "$dir/characters.json" --weight "$1" "$2" "$3" --out "$dir/native"
        cmp "$packet" "$dir/native/$(basename "$packet")"
    done
    python -B review_three.py --repository "$production" --libraries "$scratch/lib" \
        --out "$dir/review.json" "$dir/native/"*.json
    python - "$dir/review.json" "$dir/published/review.json" <<'PY'
import json, sys
def records(path):
    with open(path) as src:
        return sorted(json.load(src), key=lambda row: row["weight"])
assert records(sys.argv[1]) == records(sys.argv[2])
PY
    python -B three_flavour_inventory.py --two "data/$g.zip" --three "data/three-$g.zip"
done
~~~
