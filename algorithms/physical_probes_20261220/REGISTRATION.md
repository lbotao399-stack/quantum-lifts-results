# Two direct physical probes in the first eligible SU(3) block

20 December 2026, Asia/Shanghai. [Starting commit](https://github.com/lbotao399-stack/quantum-lifts-results/tree/d1fb19762543717f7b8485071213349baf6e957a). This registers the direct-correlator route of [L-G01](../../research-roadmap/unified/MILESTONES.md#l-g01) for [L-G03 and L-G04](../../research-roadmap/unified/MILESTONES.md#l-g03). Neither new physical probe matrix, spectrum nor any new control spectrum has been computed. The previous [128-level validation](../chaos_calibration_20261211/README.md) and the [SU(3) survivor census](../su3_primary_20261220/README.md) are prior information.

## Physical block and order of limits

Use undeformed four-dimensional $\mathcal N=4$ SYM at gauge group $SU(3)$ and zero vacuum angle. Take the complete physical cohomology at nonzero weak coupling first. Use only its fixed-rank limit along the positive real coupling ray, with the radial inner product and mixing prescription of [the physical channel](../su3_primary_20261220/WARD.md). Require a proof of survival under the ordinary discrete weak-cusp spectrum and Ward hypotheses, including the possibility of a beyond-all-orders lift. State the hypotheses separately. Count no energy spacings of the BPS Hamiltonian.

Select the least $j$ in the proved window through 30 with a compact block containing a fortuitous state in a limiting length sector of multiplicity at least 128. The prior counts give
$$
j=26,\quad E=11,\quad J_L=m_L=2,\quad J_R=0,\quad
(R_1,R_2,R_3)=(3,2,2),\quad C=-1 .
$$
Retain the full flavour triplet with Dynkin labels $(1,0)$. The complete multiplicity is 145. All native charges are $(s,s;5-s,4-s,4-s)$ at length $Y=9-s$, $0\le s\le4$. The multiplicities in that order are $1,0,143,0,1$. The seven-letter space contains 142 stable directions and one further direction. Include every descendant and every mixed entry. Recheck all these counts and both adjoint equations. The length decomposition is to be used only if proved for both **limiting** correlators. The [first USp(4) product registration](../physical_diagnostic_20261204/REGISTER.json) is retained as its own experiment. With at most 23 weak multiplicities it cannot supply the required 128. No information from that spectrum will enter this test.

## Observable normalization

Work on the unit radial cylinder. Use the actual canonical fields and the charge generators normalized by $E$ and $R_1+R_2+R_3$. Take the following two independent local insertions, integrated once over the unit three-sphere with the charge measure.

1. In the quadratic energy density, apply the Lie derivative of the left Cartan rotation once on **each** elementary field. Include the spin action.
2. In the quadratic density of the internal charge $R_1+R_2+R_3$, apply the same rotation derivative twice on **each** field.

Use real Lie derivatives on both fields, giving nonnegative paired powers. The gauge field in the energy density enters through its curvatures. Covariantize spatial derivatives, take vacuum-subtracted renormalized insertions with these free limits, and keep the Ward normalization of the parent charges. No adjustable scale, fit or chosen matrix element occurs. An equivalent calculation of the limiting Wick entries marks each field of energy $E$, left weight $J_L$ and internal charges $R_i$ with $E J_L^2$ or $(R_1+R_2+R_3)J_L^4$ respectively. Prove that rule. Evaluate the correlators directly between the full physical states. Keep the full metric in the spectral pencil. These are two separate probes of energy and internal charge, with different angular moments.

Before computing spacing statistics, check the common symmetries of both forms relative to the physical metric. The expected multiplicity class has real conjugation of square $+1$ and scalar common linear commutant at length seven. Prove or disprove this. Report any extra degeneracy. Do not combine inequivalent sectors or count the three flavour copies as independent. The two singletons supply no spacings. If the complete 143-level sector cannot be certified with simple spectra for both probes and no further common symmetry, report the failure and do not use the matched inference.

## New matched calibration

Use [seeds.txt](seeds.txt), SHA256 `0ce4d9aa0c5e3cea505a559a3372447cdd3ace142ea62a47274c62344cef91b7`, 4096 independent OS-entropy seeds in fixed order under the same uniform seed model as the earlier test. The first 2048 are structured, the last 2048 random. Use the same SHA256 stream, with four big-endian eight-byte words per digest and the low requested bits. No pilot, resampling, stopping rule or omitted failure.

* Structured reference. Draw 143 distinct 40-bit words, ignoring duplicates, sort, divide by $2^{40}$ and add one. Conjugate the diagonal by four right-accumulated sign Householder reflections. The active indices of each are 128 successive indices starting at $0,15,0,15$, respectively, in zero-based order. Stream bits give signs $2b-1$. Use the exact orthogonal conjugation. The exact spectrum is the input list. Test the numerical recovery including representation error.
* Random reference. Use the 143 by 143 symmetric 21-bit dyadic Wigner generator of [the earlier test](../chaos_calibration_20261211/run.py), shift 144. Certify every ordered eigenvalue by a complete residual and orthogonality calculation.

Use a second solver or independent exact test and nonorthogonal coordinate change on at least the first two matrices of each type. Recheck the nontrivial protected control, null rejection, antiunitary class and common commutant. Treat numerical non-resolution as a failure. Store all reference spectra and bounds and all physical forms. Use exact arithmetic or outward bounds including the input conversion. Require disjoint simple eigenvalue intervals for a spacing decision and width below $10^{-6}$ for the mean ratio. Give independent checks on the decision arithmetic.

## Statistics and decision

Apply this to all 143 levels of each complete multiplicity spectrum in increasing order. No unfolding, trimming, pooling, outlier exclusion, smoothing or chosen bulk window. For successive gaps take the smaller divided by the larger. Average all 141 ratios. An interval strictly above $12/25$ is random-like, one strictly below is structured-like. Count an undecidable control as an error. For the one-sided binomial tests of false positives and misses, use significance $1/40$ each with $2048$ trials per reference. Retain the original per-probe limits $1/100$ and $1/10$. Also test the stronger miss limit $1/20$ for a joint decision. The respective largest acceptable error counts are 11, 178 and 83. Both probes must exceed threshold for joint local random-like evidence. The joint false-positive probability is bounded by that of either probe. A joint power guarantee of $9/10$ needs the stronger miss bound by the union bound. No independence of the physical probes is assumed.

For the long-range test take all 123 runs of 20 gaps and average
$$
\left(\frac{2\lambda_{i+10}-\lambda_i-\lambda_{i+20}}
{\lambda_{i+20}-\lambda_i}\right)^2 ,
\qquad 1\le i\le123 ,
$$
where $\lambda_i$ are ordered physical probe values or reference levels. This tests relative fluctuations over two successive ten-gap intervals. Compute conservative two-sided finite-model rank probabilities for **both** statistics against **both** references on **both** probes. For each tail include the target once, count ties and interval overlaps against rejection, and divide by 2049. Double the smaller tail and cap at one. Use Bonferroni threshold $1/160$ per comparison for the family of eight at $1/20$. Give rank uncertainty from the intervals. No within-spectrum independence assumption. The rank tests concern exchangeability with the specified finite generators. They are distinct from the operating-characteristic calibration of the adjacent-gap classifier.

For agreement with the random reference require both local classifications random-like, rejection of the structured reference in both statistics for both probes, and no rejection of the random reference. Reverse the roles for the structured hypothesis. Otherwise report a mixed or inconclusive result, specifying rejections of both models. The comparison is restricted to the fixed-rank weak limit. No extrapolation to strong chaos, other charges or nonzero-coupling spacing scales is allowed.
