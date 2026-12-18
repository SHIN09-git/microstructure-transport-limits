# A bounded positional ambiguity with matched volume and every axial section

Research draft; not peer reviewed. Under bounded hidden position errors of radius s, the linear-in-s conductivity ambiguity can survive **exact** phase volume and every coordinate-axial cross-sectional volume profile. This improves the simple unequal-volume slab example, not the upper theorem. No noisy labels are needed. This is a synthetic periodic continuum at fixed contrast two and fixed sufficiently small positive reach. It does not claim matching minimum cuts or full three-dimensional percolation.

Use the (x,z)-torus with other coordinates passive in d≥3. Take flat high slabs with endpoints \(0,1/4\) and \(1/2,3/4\). At each x translate the entire first slab in z by \(a\cos(kx)\) and the entire second slab by \(a\cos(kx+\theta)\), where \(k=2\pi\) and a is a fixed sufficiently small positive amplitude. Their thicknesses are exactly 1/4. Both remain disjoint at all x, even with periodic wrapping. Write \(A_\theta\) for this two-phase geometry. All profiles giving high-phase volume in each x-section are identically 1/2. All high-phase volumes in the z-sections are independent of \(\theta\): for each translated slab individually the shift at uniform x has the same cosine pushforward law for every phase angle, and the two slab indicators add everywhere. Any other axial section is passive and has fixed phase volume 1/2. Thus all projected volume profiles and their complements, not just finitely many sampled sections, match exactly. The four interfaces are graphs with Hessians \(O(a)\) and fixed mutual separation. By the normal quadratic chord estimate (Taylor on each graph, followed by the equal-distance identity for a purported double nearest point) their reach exceeds a fixed small positive \(\rho\).

## 1. The relative phase angle changes the true horizontal conductivity

Let \(\sigma_0(z)\) be 1 in the flat slabs and \(\eta=1/2\) outside. Choose two smooth periodic cutoffs in z, \(\chi_1,\chi_2\), equal to one near the respective pair of interfaces with disjoint supports around the pairs; they may be identically one on each slab and have support extending a fixed way into the adjacent gaps. Put
\[
 S(x,z)=a\chi_1(z)\cos(kx)+a\chi_2(z)\cos(kx+\theta),\qquad
 T_\theta(x,z)=(x,z+S(x,z)).
\]
For small fixed a the map is increasing in z and takes the flat phases to \(A_\theta\) exactly. It commutes with period translations, so affine cell gradients preserve the imposed macroscopic load. Its exact pullback coefficient in the x,z directions is
\[
 \sigma_0
 \begin{pmatrix}
 1+S_z&-S_x\\
 -S_x&(1+S_x^2)/(1+S_z)
 \end{pmatrix}.
\]
Other directions are passive; their averaging leaves the x-load minimum unchanged. For the uncorrected affine x-load, the energy is \((1+\eta)/2\), because \(\int \sigma_0 S_z=0\) by equal shifts at the two endpoints of each slab. The divergence source is exactly \(-\sigma_0'(z)S_x\), since the mixed second derivatives cancel and only the flat interface distributions remain. In particular the source is exactly linear in a, independent of the precise interior cutoff. Subtracting the positive energy of its inverse corrector from this affine trial energy is the cell minimum, by completion of the square.

The flat coefficient inverse at the source's fixed x Fourier mode reduces to the positive z operator \(L_z=-\partial_z(\sigma_0\partial_z)+k^2\sigma_0\). With \(w_1=\delta_0-\delta_{1/4}\) and \(w_2=\delta_{1/2}-\delta_{3/4}\), put \(C_{12}=\langle w_1,L_z^{-1}w_2\rangle\). At prescribed interface values the exact interval minimizer has hyperbolic-sine profile; a layer of length 1/4 and coefficient \(\sigma\) contributes \(k\sigma\coth(k/4)\) to each endpoint diagonal and \(-k\sigma\operatorname{csch}(k/4)\) to their off-diagonal matrix entries. Thus the four-interface matrix has common diagonal
\[
 D=k(1+\eta)\coth(k/4),\qquad
 b_H=k\operatorname{csch}(k/4),\quad b_L=\eta k\operatorname{csch}(k/4),
\]
and cyclic off-diagonals alternating \(-b_H,-b_L\). The source vectors \(w_1+w_2=(1,-1,1,-1)\) and \(w_1-w_2=(1,-1,-1,1)\) are eigenvectors of this matrix with eigenvalues \(D+b_H+b_L\) and \(D+b_H-b_L\), respectively, and each has squared norm 4. Consequently
\[
 C_{12}=\frac1{D+b_H+b_L}-\frac1{D+b_H-b_L}<0 .
\]
In the full cell the first nonzero loss relative to the affine energy is therefore
\[
 \frac{a^2 k^2(1-\eta)^2}{2}
   \big[\langle w_1,L_z^{-1}w_1\rangle+
        \langle w_2,L_z^{-1}w_2\rangle+2C_{12}\cos\theta\big],
\]
where 1/2 is the average of \(\sin^2(kx)\) and the cross average is \(\cos\theta/2\). This is the true regular perturbation of the PDE, not a transport proxy. In the flat-energy Hilbert space the pulled-back operator differs from identity by \(O(a)\) and its \(\theta\) derivative is \(O(a)\); inverse differences and derivatives are \(O(a)\) by the Neumann series, or the inverse derivative formula. The source and its \(\theta\) derivative have dual norm \(O(a)\). Replacing the actual inverse by the flat inverse therefore changes this energy loss **and its \(\theta\) derivative** by \(O(a^3)\), uniformly near \(\theta=\pi/2\). Since \(C_{12}\ne0\), choose a sufficiently small but fixed and obtain a true conductivity derivative bounded away from zero in absolute value on some fixed neighborhood of \(\pi/2\), with bound of order \(a^2\).

## 2. Identical observations despite the matched side information

Compare \(\theta_1=\pi/2\) to \(\theta_2=\pi/2+s/(2a)\) for sufficiently small s. Every nominal point x in specimen A₁ may be observed exactly. For specimen A₂, let the hidden actual coordinate be \(T_{\theta_2}(T_{\theta_1}^{-1}(x))\), a systematic position error. Its Euclidean displacement in the z-coordinate is at most \(a|\theta_2-\theta_1|\le s/2\), by the cutoff bound. Its exact phase label in A₂ is therefore precisely the nominal phase label in A₁. The permissible radius-s model includes both scenarios and they have identical transcripts at all nominal sites for arbitrary adaptive queries. The added exact side information of section profiles and volume is also identical. However the rigorous true horizontal conductivities differ by at least \(c\,a s\), of order s at the chosen fixed a. Contrast two bounds these conductivities away from zero, so their relative accuracy neighborhoods at factor \(1+c's\) are disjoint. No acquisition algorithm can have worst-case failure below 1/2 for a prescribed error below that scale in this model. The construction allows a stationary **specimen-dependent** positional calibration error. It does not imply impossibility if an independent known physical position map is provided.

Run python3 matched-check.py | cmp - matched-replay.txt. The checker verifies the matrix calculation and the second-order coefficient numerically for the chosen contrast, not a claim of a finite-amplitude experimental gap.
