# Precision cost of using weak anisotropy instead of additional heat ports

Author self-check; deterministic bounded-error thermal inverse model, not a device error or a claim about unmeasured modes. In the [periodic bandlimited thermal problem](../electrothermal-bandlimited-spatial-probe-counts/README.md), an isotropic shell with m unoriented Fourier pairs has real dimension 2m. A known [weak anisotropy](../electrothermal-anisotropy-two-port/README.md) separates those pairs spectrally, reducing **exact** spatial ports to two. This note quantifies how the required readout precision deteriorates as the spectral splitting vanishes.

Consider a fixed formerly degenerate shell, with m≥2 distinct anisotropy offsets z_j (fixed real numbers), known thermal poles −(a+δ z_j), a>0 and δ>0 small enough that the poles stay a definite distance from the imaginary axis. Other shells are absent, or their contribution has been removed exactly. Two calibrated heat locations are chosen so their linear phase maps are invertible with fixed, nonzero sine factors on each pair. The unknown shell coefficients lie in a bounded neighborhood around a common positive reference with no shell contribution; positivity is preserved by sufficiently small perturbations. At each of two ports observe the exact response plus adversarial complex error at most ε. Then the sharp worst-case order of error for recovering the shell coefficients is

    min{1, ε / δ^(m−1)}.

The matching lower bound allows an entire imaginary-axis observation, even adaptively selecting frequencies. Upper bound uses only m fixed distinct complex frequency observations per port and readily can use conjugate relations to reduce this sufficiency count. Constants depend on the fixed offsets, anchor geometry, rate and positivity neighborhood, but not on δ or ε. This is an isolated-shell lower bound for the two chosen ports, not a lower bound after adding extra independent spatial projections.

## Upper: the collapsing-pole cost is explicit

For one port R(s)=∑_j c_j/(s+a+δ z_j), with c_j unknown real weights. The known denominator D_δ(s) is bounded on any fixed set of m distinct physical frequencies. Thus m noisy values give numerator polynomial P(s)=D_δ(s)R(s), of degree at most m−1, to coefficient error O(ε) via ordinary interpolation at the fixed nodes. Recover c_j=P(−a−δ z_j)/D'_δ(−a−δ z_j). The denominator derivative is δ^(m−1) times the fixed product of offset separations (up to sign); numerator evaluation at these bounded pole locations preserves the coefficient error scale. The same holds at both heat ports. Inverting the two phase projections per pair costs only a fixed constant under the stated sine condition. If δ is so small that this bound exceeds the class diameter, return a bounded reference rather than interpreting unstable coefficients.

## Lower: match many thermal resolvent moments

Choose a nonzero real vector v with ∑_j v_j z_j^k=0 for all k=0,...,m−2, fixed normalization. Distinct offset nodes give such a vector by Vandermonde rank (one may take standard barycentric weights). The signed shell perturbations need not use positive port weights; each port is a signed phase projection of a profile that is nevertheless positive as a field. Choose the physical Fourier pair coefficients so the first port sees weights v and the second port sees identically zero weights: this is possible pair by pair using the two invertible phase maps.

At any s=iω, expand 1/(a+s+δz_j) through degree m−2 in δ. All those terms cancel in the first-port contrast, and the exact geometric remainder is bounded by C δ^(m−1) uniformly since |a+s|≥a and |a+s+δz_j|≥a/2. Scale the perturbation by a constant times min(1,ε/δ^(m−1)) and add/subtract it around the positive reference. Both profiles then fit its full reference observation under the same bounded error tolerance, and differ by that order in any fixed norm on the shell. No independent stochastic-noise or unknown-pole model is included. Nor does this contradict exact algebraic uniqueness at every δ>0 with noiseless data.

This formalizes the tradeoff: nearly degenerate modes require high spectral precision if retaining only two spatial probes, whereas genuinely independent spatial probes through the isotropic shell can eliminate the splitting requirement entirely. The result does not license attempting to tune real thermal media without validating the assumed unchanged resistance pattern.

Run `python3 check.py | cmp - replay.txt`. Exact rational synthetic residues verify moment cancellation and splitting order.
