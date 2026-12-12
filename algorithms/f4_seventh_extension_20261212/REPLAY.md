# Replaying the seventh-power extension calculation

Run from this directory under Linux with Python 3.10 or newer, GNU C++17 and GMP including its C++ headers. Python uses only the standard library. Use a fresh working directory.

```sh
scratch=$(mktemp -d)
python3 -B replay.py "$scratch"
```

This regenerates the colour tables, all highest vectors, all projected equations and a five-column integer kernel. It then checks the ranks by a separate integer Gram calculation and verifies all output highest weights. The final receipt is compared with [receipt.json](receipt.json). Assertions must be active. A discrepancy stops the replay. No precomputed factor matrices or online inputs are needed.

The [source inventory](SOURCE.md) and [first-page prerequisites](README.md#the-dual-question) are prior results of the project. Their own replay commands are linked there. This script covers the new extension calculation from the original native Lie algebra data.

## Inputs and rational completeness

[The encoded data](native.b64) reproduce [the original compressed JSON](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/f4/j36_source/first_page/inputs.json.gz) byte for byte. Its SHA-256 is `2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b`. The program uses the bracket, metric, inverse, simple-root indices and longest Weyl action. It does not use the earlier tensor seeds or coefficients. [prepare.py](prepare.py) rechecks Jacobi, metric invariance, the opposite-root involution, positivity of the contravariant form and the adjoint Casimir. It enumerates the abelian ideals in degrees three, four and five. It computes the scalar character from exterior powers and decomposes it by the Weyl denominator. The arithmetic is integral or rational throughout.

[full.txt](full.txt) has one row per scalar type. The columns give Dynkin label, ghost multiplicity after all pure-ghost and spin equations, scalar multiplicity and cumulative sum of their products. The last column ends at 239. The label order is lexicographic. Within each type the scalar copy is the outer index and the ghost copy is the inner index.

To prove the ghost multiplicities, start with the two full weight spaces of fifth exterior words in [TENSORS.md](TENSORS.md#exact-highest-weight-coordinates). Impose the bracket equations and the simple raising powers in each. The recurrence to the four-ghost extremal component is linear on the original two lists. At nonpositive denominators it takes either the prescribed lowest line or zero. Append all mixed and spin equations on the resulting lists. Clearing the nonzero recurrence denominators gives an integer matrix. [mix.cpp](mix.cpp) factors this same calculation by first finding kernels of the separate bracket and simple-power equations and then restricting the remaining equations to those kernels. This is ordinary successive linear elimination. The two full computations at 1009 and 1048571 yield identical nullities in all 53 blocks. The nonzero recurrence denominators are invertible at the primes used, as checked by modular inversion. Thus each modular nullity bounds the corresponding rational nullity **from above**. This use of reduction does not assume semisimplicity in positive characteristic.

[The lifting data](lifts.json) give a short construction of integral witnesses. [rebuild.py](rebuild.py) uses the lexicographically first independent coordinate rows at 1048571 as a square pivot minor. At each listed prime it makes that same minor the identity by column operations. It then multiplies the columns by the listed integral scales, combines residues by Chinese remaindering, and chooses centered representatives. Each block uses the indicated prefix of the prime list. The largest integer seed coordinate uses 159 bits. The scales came from rational reconstruction followed by clearing denominators in individual columns. The proof does not require a height bound or a uniqueness assumption for reconstruction.

[big.h](big.h) verifies the resulting columns over the integers. A diagonal minor witnesses independence. All seed weights, raising powers and exterior bracket equations are checked before descent. The recurrence uses a common integer denominator per layer. Both mixed and spin residuals must vanish exactly. These tests bound each rational nullity **from below**, matching the two upper bounds. In particular a bad lifted coordinate or a bad prime cannot be justified by a checksum alone.

## Marked factors and their tests

[exactscalar.h](exactscalar.h) computes the scalar kernels in rational arithmetic and uses the one-adjoint coupling in the [tensor calculation](TENSORS.md#one-adjoint-recoupling-of-the-marked-equation). [exactx.cpp](exactx.cpp) writes the scalar highest vectors and their marked images in `qx/`. [exacty.cpp](exacty.cpp) writes the dual coupled ghost factors in `qy/`. The zero-weight adjoint projection uses the full inverse Gram matrix and checks recovery of every top component. The isotypic descent leaves zero residual.

A file with a single label stores an input scalar block. A name with two labels stores a factor for input $\lambda$ and output $\mu$. The first line is the number of nonzero coordinate rows. Each subsequent line is an integer coordinate key followed by all rational coefficients. Coupling index precedes copy index in each marked block. The low 52 bits are the exterior word. For a scalar row the field beginning at bit 60 is the spectator branch in the order $0000,0002,0100,2000,0020$. The marked colour is stored beginning at bit 52. Ghost rows carry just the exterior word. The scalar-bracket rows and the spectator rows use the first four spectator branches.

[highest.cpp](highest.cpp) is a separate implementation of the highest-weight tests. It uses no solver header. It reads the native Lie bracket, replaces one index in an ordered list at a time and sorts the list with its permutation sign. It checks the weight and all four required raising powers over the integers on **every** scalar, marked scalar and projected ghost block. It checks the same-species bracket contraction on every projected ghost block. The [separate tests](highest_result.txt) cover 122349 scalar coordinate rows in 574 files and 2396984 ghost coordinate rows in 539 files. [audit.py](audit.py) also recomputes the rational scalar-bracket rank block by block with Python fractions. All 35 quotient multiplicities agree with the [previous scalar character](../f4_complete_source_20261124/seventh_ward_complete_inventory.json). In particular the sum after multiplying by the new ghost multiplicities is 87.

## First rank method

[resolve.cpp](resolve.cpp) forms the two row spaces separately at each output weight. It selects independent rational rows using residues at 1009. It computes their exact annihilators and tests every raw factor row on those annihilators after clearing denominators. The selected rows therefore span the raw factor spaces. Their pairwise contractions give all the required equations. A separate subset with spectator branch below four suffices for the lower bound on $W$.

[The solver log](exact_result.txt) gives the output label, the counts of raw scalar and ghost rows, the two factor widths, the two selected row counts, the spectator row count and the cumulative lower ranks of $D,W$. Its last two lines give the final ranks. The 52 nonempty outputs yield 1704 compressed equations. The arithmetic over 1009 only supplies lower rank bounds and row selections. The program finds the rational nullspace on the 234 independent rows, clears denominators in each of its five columns and evaluates **every** compressed equation on the result. The integer matrix has 239 rows and five columns. Its compressed bytes are split between [part 1](kernel-1.xz.b64) and [part 2](kernel-2.xz.b64). Use `python3 -B read_kernel.py > kernel.txt` to recover it directly. The replay independently constructs it again and checks every byte. Its image under the scalar-bracket tests has rank at least three.

## Independent integer Gram method

[gram_check.cpp](gram_check.cpp) shares no header, elimination code or compressed rows with the solver. It uses the same raw factor files and the proposed integer kernel. At each output it forms the two positive Gram matrices on **all** scalar and ghost coordinate rows. It clears denominators by scaling each row by a common positive integer across all input labels and all copies. Such scaling changes no kernel.

For input labels $\lambda,\lambda'$ with scalar copies $i,i'$ and ghost copies $j,j'$, the Gram entry of the flattened marked map is
$$
 \sum_{\mu}\sum_{r,s}
 (X_\mu^\mathsf T X_\mu)_{\lambda r i,\lambda' s i'}
 (Y_\mu^\mathsf T Y_\mu)_{\lambda r j,\lambda' s j'} .
$$
This identity follows by expanding the dot product of the two columns in the Cartesian product of the raw row sets. Restricting the scalar Gram to the first four spectator branches gives the second Gram for $W$. The unmarked scalar Gram repeated in every ghost copy gives the Gram for $k$.

Over the rationals a real Gram matrix and the original matrix have identical kernels, since $v^\mathsf T D^\mathsf T D v$ is a sum of squares. The program verifies that the integer Gram of $D$ kills the proposed kernel exactly. It evaluates the ranks of the three Gram matrices, the image of the kernel under the scalar Gram, and the kernel columns themselves by separate fraction-free reductions at 1000003 and 1000033. [The results](gram_result.txt) give $234,149,152,3,5$ at both primes. These bounds suffice even if a Gram rank could drop after modular reduction. The scalar rank is also computed directly over the rationals. The exact equality of images in the [dimension argument](README.md#the-ranks-that-decide-the-question) completes the proof.

To compare factor files across implementations, [audit.py](audit.py) hashes each directory in lexicographic filename order, omitting completion flags. For each file it includes the filename followed by a newline, the header and all rows sorted by the integer coordinate key. This removes dependence on iteration order in a hash table.
