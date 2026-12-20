# One long-wavelength energy curvature breaks the full Boltzmann pseudotemperature gauge

Research draft, author self-checked; no independent review or experiment. This sharpens the [two-readout uniqueness note](../phonon-bte-dual-temperature-readout/README.md): the second readout is only its **quadratic spatial-wavenumber coefficient along one direction**, as a function of Laplace frequency, not all energy traces. The forward law, energy-conservation pseudotemperature and restrictions are as in [Minnich, Phys. Rev. B 91, 085206](https://doi.org/10.1103/PhysRevB.91.085206), Eqs. (1)–(5). The measured curvature is an ideal normalized observable; relative calibration, finite precision and practical estimation of this coefficient are not guaranteed. H alone has an exact [continuous nonuniqueness](../phonon-bte-all-direction-continuum-gauge/README.md).

**Theorem.** Assume the compact even law ν of (a,v), 0<a_min≤a≤a_max, normalized as weights C a. Suppose H(s,q) is known on any nonempty open positive-s/wavevector set. Select one direction e carrying nonzero transport, in the precise sense ∫(e·v)^2 dν>0. It suffices in addition to know, for s in any open positive interval,

     B(s)=−s² [r²] E(s,r e),

with exact E the normalized total deviational energy. Then the joint rate/velocity law is uniquely identifiable. If the selected direction has no transport, both along-direction curvatures vanish and this auxiliary choice supplies no information; a nonzero curvature of H^(-1) detects a usable direction in the ideal model.

**Derivation.** Write W=s+a+i q·v, J=∫a^(-1)dν and m′=∫(s+a)^(-1)dν. Set D(s)=∫(e·v)^2/(s+a)^2 dν. Parity makes odd r coefficients vanish. The logarithmic potential M=∫log W satisfies M(s,r e)=M(s,0)+(D/2)r²+O(r⁴). The pseudotemperature identity H^(-1)=s+r M_r/M_s gives the positive coefficient R(s)=[r²] H(s,r e)^(-1)=D/m′. The normalized energy law is
   
     E(s,q)=J^(-1)∫ [a^(-1)+H(s,q)]/W dν.

Using H(s,r e)=1/s−(D/m′)r²/s²+O(r⁴), expand the other factor:
   
     [r²] E = − D/(J s²) − ∫ (a^(-1)+1/s)(e·v)^2/[J(s+a)^3] dν.

The coefficients simplify since (a^(-1)+s^(-1))/(s+a)^3=1/[a s(s+a)^2]. Adding D/s² inside the integral gives
     
     B(s)=∫ (e·v)^2/[J a(s+a)] dν. 
     Hence   [s B(s)]′ = D(s)/J ,   [s B(s)]′/R(s) = m′(s)/J .

Thus the available curvature determines m′/J; analyticity extends equality from a positive interval to positive s, and s m′→1 sets the unknown scale J. Integrating m′ determines M(s,0), since M(s,0)−log s→0 at infinity. As in the two-readout proof, on each wavevector line H fixes the level curves of M: near r=0, (H(s∂_s+r∂_r)−∂_s) M=0 and M_s>0, so two candidates with the same H have locally the same levels up to a scalar reparameterization; the recovered M(s,0) fixes it. Real analytic continuation gives identical M in every direction. Mixed moments from its expansion at large s fix ν. No H Taylor truncation is used for the full forward equality; only the auxiliary readout is restricted to curvature.

An exact rational identity check is provided by python3 check.py | cmp - replay.txt. The formulas differentiate analytic ideal data; no stable derivative-estimation or extrapolation claim is made.