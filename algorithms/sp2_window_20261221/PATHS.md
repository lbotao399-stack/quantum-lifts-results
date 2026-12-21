# Three paths and two controls

[Registration](CHANNELS.md) · [Full first image](RANKS.md#the-first-differential) · [Matrices](first.cpp) · [Replay](first.txt)

Start with the unique $DCC_8$ class. For the shifted test subtract one from each of the first three rows of every diagram, insert a fourth row of length two and subtract one from the letter count. This starts at the unique $CBBB_7$ class. Use the transposed row convention $A=1,B=2,\ldots$. Each one-box inclusion applies a Taylor translation and each two-box inclusion multiplies by the polarized quadratic. The five columns in order are

| Column | Unshifted | Shifted |
|---:|---|---|
| 1 | $DCC,DDC,DDD,DDDB$ | $CBBB,CCBB,CCCB,CCCBB$ |
| 2 | $DCC,DDC,DDCA,DDDB$ | $CBBB,CCBB,CCBBA,CCCBB$ |
| 3 | $DCC,DDC,DDCB,DDDB$ | $CBBB,CCBB,CCBBB,CCCBB$ |
| 4 | $DCC,DCCA,DDCA,DDDB$ | $CBBB,CBBBA,CCBBA,CCCBB$ |
| 5 | $DCC,DCCA,DDCB,DDDB$ | $CBBB,CBBBA,CCBBB,CCCBB$ |

## Horizontal projection

In [slots.cpp](../frontier_20261220/slots.cpp) the horizontal strip has second coordinate one. The first coordinates are normalized to sum to one. For adjacent interchangeable boxes with content difference $d$ in order, exchanging them gives ratio $(d-1)/(d+1)$ by the conjugate vertical rule. Content means column minus row. The [one-step maps](../frontier_20261220/products.cpp) project with the second coordinate, so the coefficients on composite paths in the horizontal projection are the first coordinates summed over the corresponding orders.

The remaining boxes of $DDDB/DDC$ have contents $1,-3,-2$. The two boxes in the last row must stay in that order. Putting the isolated box first, second, or third gives
$$
1:\frac53:\frac53\frac42=1:\frac53:\frac{10}3,
\qquad
\left(\frac16,\frac5{18},\frac59\right).
$$
Shifting decreases all three contents by one. For the fully symmetric three-slot projection the Leibniz term translating the quadratic vanishes since it belongs to the hook $(2,1)$. Hence translation then multiplication equals multiplication then translation on this projection. Write $v_i$ for the columns of either test. The first order of operations gives the first two columns with weights $1/6$ and $5/6$. In the reversed order only the third column contributes, with weight $5/9$. The other intermediate cohomologies vanish,
$$
\dim H^{10}(DDDA)=2527-1613-914=0,
\qquad
\dim H^9(CCCBA)=3020-2037-983=0.
$$
It follows that
$$
\frac16v_1+\frac56v_2=\frac59v_3 .
$$

For $DDCA/DCC$ the two contents $2,-3$ give weights $2/5,3/5$. Two translations anticommute, giving $2v_2+3v_4=0$. For $DDCB/DCC$ the three contents $2,-3,-2$ give weights $1/5,3/10,1/2$. Multiplying first gives only zero intermediates,
$$
\begin{aligned}
\dim H^{10}(DDCA)&=1357-1026-331=0,&
\dim H^9(CCBBA)&=781-603-178=0,\\
\dim H^{10}(DCCB)&=1535-1198-337=0,&
\dim H^9(CBBBB)&=313-254-59=0 .
\end{aligned}
$$
The same Leibniz argument followed by the last translation gives $v_3+4v_5=0$.

## Full quotients

The [dense calculation](first.cpp) chooses each starting class directly from the split kernel modulo the whole incoming image. At $DDDB_{10}$ the incoming rank is $7453+1=7454$ including the first pair. At $CCCBB_9$ it is 4716. The first two columns remain independent after projection against these entire images at 251 and 239. Exactness of the incident ranks lifts this lower bound. The three rational identities give both upper bounds. In the registered order the common kernel is the line
$$
\mathbb Q\left(-\frac3{10},-\frac32,1\right).
$$
Its reductions with last entry one are $(75,124,1)$ and $(-72,118,1)$. Appending the controls adds the kernel vectors
$$
(0,2/3,0,1,0),\qquad(3/40,3/8,0,0,1)
$$
to the first vector padded with two zeros. The common rank is two on both sets of columns. The [full marked comparison](PRODUCTS.md#constant-relations) has 42 input directions at this type.
