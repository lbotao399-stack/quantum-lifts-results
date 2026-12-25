# Checks independent of the length-thirteen Euler count and the target restriction

## Lowering the translated class

In the [archived signed data](../su3_window_20261221/level36/data/su3-36.json.gz), at positive sign and $Y=13$ the predecessor dimensions are
$$
\dim H(IDD)^+=0,\qquad \dim H(JDC)^+=0,\qquad
\dim H(JDD)^+=1 .
$$
The first two diagrams exhaust the removable corners of JDD. Thus every Taylor lowering of the positive JDD class vanishes in cohomology. Use the [right append and weighted right contraction](../su_windows_20261220/PROOF.md#taylor-lowering) in the first flavour. On the compact highest vector of weight $(10,4,4)$ their anticommutator acts by total degree minus the number of first-flavour slots,
$$
18-10=8 .
$$
Appending a highest vector to a highest vector selects KDD, and lowering its class gives eight times the original class. This proves the missing lower bound independently of the alternating sum. It also checks the direction of translation. The archived proper rank at this sign is one. Translation is an odd derivation for the classical product, so this class is still proper. Stable trace products cannot account for any of this positive-sign odd length.

## Transport of the obstruction

The JDD line survives through order two by the [level-36 calculation](../su3_window_20261221/level36/PARTNERS.md). It is outside the only recombining pair there, of negative sign and length eleven. Take a lift through order two with the representative used in the [construction](README.md#representative-and-complete-first-equation), adjusting by a total boundary if necessary.

[Translation covariance](../su3_window_20261221/level34/PARTNERS.md) follows directly for the [ordered integral](../n4_d2_20261219/WARD.md#the-ordered-integral). A common translation leaves every incident odd difference unchanged. Each of the two barycentric lists sums to one, so differentiating the translated integrand appends the same slot to the output. The zero-jet terms of the classical identity vanish by simultaneous gauge invariance. The translated three coefficients therefore solve all three equations through order two. In particular for this choice of correction the residual is minus the classical boundary of the translated second correction. Replacing the correction by the section solution can change its class only by the first map. Thus the induced rank is zero independently of localization on the target.

## Projection and quotient checks

* In transposed coordinates the dotted-first highest weights of the three diagrams in order have dotted entries $(3,3),(4,4),(5,5)$ and flavour entries $(9,2,2),(8,1,1),(7,0,0)$. This independently gives the two adjacent first shifts. The first three rows are recovered by adding two to these flavour entries, and the remaining two-box rows by subtracting three from the second dotted entry. No predecessor of KDD or successor of IBBBB is possible. Covariant tensor summands have one highest line. The page map uses the Taylor identities, so multiplicities of those summands suffice.
* Before passing to cohomology any projected homogeneous first correction must contain the flavour shape JCC. Removing a vertical triple reduces any row by at most one. To reach IBBBB, the first three rows before removal are consequently exactly JCC. The two remaining boxes have dotted determinant type, hence are horizontal in transposed slots. This forces JCCB. On this summand the $300$ independent diagonal columns exhaust the first source at length twelve. Their closed completions exclude a hidden lower image. The section construction retains the kernel in every other summand as well.
* In the target $12600+12811+158=25569$. The diagonal calculation uses multiplication and translation on commuting jets. It does not use kernels of the finite-colour split for marked representatives. Together with $12811+7079=19890$ at the following length, this checks the full classical dimensions with the two incident maps. The argument never promotes a modular null vector alone to a rational cycle.
* Negative sign is computed as a separate control. There is no identification of the two signs, no projection to a derivative quotient within the channel and no exclusion of channels elsewhere at this level.
