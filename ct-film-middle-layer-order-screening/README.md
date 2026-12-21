# Two-sided film data can hide the order of buried layers even at relative precision

Research draft, author-side checked. A [single reaction insert](../ct-two-port-film-depth-readout/README.md) changes the log through-transfer by an algebraic amount despite exponentially small absolute transmission. This does **not** extend to identifying the order of several inserts. Two equal inventories with swapped middle layers have a relative through-channel difference of order \(\kappa^{-4}e^{-2\kappa g}\), which is exponentially small even when the entire tiny transmitted amplitude is normalized away. The two reflection/self-admittance channels are no better in the example. The analysis is for a static two-face diffusion/reaction model; it is not a multilayer instrument calibration.

## Two profiles, same inventory

Use −a v''+q v=0 on [0,1], fixed positive a, driven at either face. The baseline coefficient is A²+b lambda+c s with b,c>0 known, lambda,s≥0, and write \(\kappa=\sqrt{(A^2+b\lambda+c s)/a}\). Add four constant positive reaction increments eta_1,...,eta_4 in blocks of equal thickness ell, separated by equal baseline gaps g and flanked by baseline end spacers e>2g (choose 4ell+3g+2e=1). Compare order 1,2,3,4 to order 1,3,2,4. Thus the reaction histogram, all layer thicknesses and the two nearest-face blocks are identical. Choose eta_1≠eta_4 and eta_2≠eta_3.

Let T=−Y_01>0 be the cross-entry magnitude of the full 2x2 static Dirichlet-to-Neumann matrix. In the free ascending/descending basis with state (v,v'/kappa), a baseline gap g gives diag(exp(kappa g), exp(−kappa g)). For block j write \(r_j^*=\sqrt{1+\eta_j/(a\kappa^2)}\) and denote \(\cosh(r_j^* \kappa\ell),\sinh(r_j^*\kappa\ell)\) by c_j,s_j. Its transfer from left to right has the form
\[
 \widetilde M_j =
 \begin{pmatrix} A_j&B_j\\-B_j&D_j\end{pmatrix},\quad
 A_j=c_j+(r_j^*+(r_j^*)^{-1})s_j/2,\quad
 B_j=(r_j^*-(r_j^*)^{-1})s_j/2 .
\]
The ratios \(r_j=B_j/A_j\) satisfy \(r_j=\eta_j/(4 a\kappa^2)+O(\kappa^{-4})\), and the remaining normalized entry D_j/A_j is uniformly bounded. This is a positive-real diffusion calculation, not an oscillatory transmission coefficient.

## Exact leading ordering signal

Divide out each free growing factor and each A_j. In every gap the normalized matrix is the ascending-state projection plus \(X=e^{-2\kappa g}\) times the descending-state projection. The all-ascending contribution to the normalized end-to-end transfer coefficient is 1 and is independent of order. One descending gap inserts the two neighboring off-diagonal blocks and contributes \(-X r_j r_{j+1}\). Terms with two or more such gaps sum to O(X²) since there are only three gaps and bounded normalized block entries. End-spacer corrections cost O(exp(−2 kappa e)) and are smaller than X² by the chosen e>2g. Transforming back to the physical input flux and value, the through magnitude is inverse to a known common prefactor times this normalized end-to-end coefficient (the original transfer entry taking initial flux to the final value). Thus
\[
 \log(T_{1234}/T_{1324})
 = X(r_1-r_4)(r_2-r_3)+O(X^2)+O(e^{-2\kappa e})
 = \frac{(\eta_1-\eta_4)(\eta_2-\eta_3)}
         {16 a^2 \kappa^4} e^{-2\kappa g}(1+o(1)).
\]
Both the sign and exponential rate are nonzero. This is an effect of neighbor order, absent from the product of all one-block transmissions. The leading algebraic relative-through correction of the earlier one-insert theorem cannot distinguish these permutations.

For each face the two compared normalized solutions obey the monotonically decaying constant-baseline envelope from the [two-port depth analysis](../ct-two-port-film-depth-readout/README.md). Since the two reaction profiles differ only at distance at least e+ell+g from either face, their corresponding self-entry difference is bounded by \(C \kappa^{-1} e^{-2\kappa(e+\ell+g)}\), by the exact product identity for a response difference. Their raw self entries are at least a kappa (by energy comparison with the baseline), so their relative differences are still smaller. Thus the entire matrix offers no larger-order relative signal, even using both faces. Uniformly over nonnegative modes/frequencies, the supremum order is attained at the scale of the DC value (kappa=A/sqrt a). In particular a bounded adversarial error at that relative scale can mask the order on every read. This is not a statement that relative noise of independent repeated reads cannot be averaged.

## Exact fixture

In a normalized film take a=1, A=20, ell=g=1/12, e=5/24, and (eta_1,...,eta_4)=(1,2,3,4). Outward rational arithmetic for the finite transfer products proves the fractional through-channel difference lies in (3.8e-8,3.9e-8) at DC, while both absolute face-admittance differences are below 2e-8. The normalized profiles have the same inventory and end blocks. Their distinguishability result is a structural comparison, not an inferred practical resolution for a particular coating.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
