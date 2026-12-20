# Two-tone cycle averages identify unknown relaxation times when the damage curvature is not zero

Author-side checked theory and rational arithmetic, not an independent review, battery experiment, operating recommendation or priority claim. Related classical system identification uses the harmonics of the unknown nonlinearity, e.g. Bai [Automatica 2003](https://doi.org/10.1016/S0005-1098(03)00149-3), and [GFRF theory](https://www.sciencedirect.com/science/article/pii/S0022460X11004925). Here the restricted setup differs in that the measured output is only a **cycle-integrated scalar**, and the unknown static curvature can itself vary with cycle phase. This supplies a possible calibration missing in the [known relaxation cascade theorem](../stack-pressure-known-relaxation-cascade-resolution/README.md).

## Exact identification

For periodic pressure u, D(u)=∫d(t,(Ku)(t))dt with K=∏(I+τ_j∂_t)^−1, positive τ_j, initially unknown. K's zero-frequency gain is normalized to 1, and u has mean zero; arbitrary fixed harmonics can still be applied at sufficiently small amplitude. Let b(t)=∂²_v d(t,0), real integrable, not identically zero. Extend the real measured Hessian bilinearly to complex exponentials; the cross terms can be obtained by polarization of real sine/cosine mixtures in the same pressure experiment. For e_n=exp(2π i n t) and n,m≠0,

    H_{n,m}=D''(0)[e_n,e_m]= B_k / ∏_j (1+i c_j n)(1+i c_j m),
    k=n+m,  B_k=∫ b(t) exp(2π i k t)dt,  c_j=2π τ_j.

If B_k≠0, reciprocal H_{n,k−n} is a polynomial of degree r in z=n(k−n):

    1/H_{n,k−n} = (1/B_k) ∏_j [1+i c_j k − c_j² z].

Thus r+1 distinct pairs with the same sum k identify the polynomial by interpolation and its complex roots identify all positive c_j with multiplicity: root real part is 1/c_j². For k=0 this is equivalent to interpolating real polynomial 1/H_{n,−n}=(1/B_0)∏(1+c_j² n²) in n². The k≠0 argument shows that curvature with zero phase average can still identify relaxation times through mixed tones. Since every integer k admits infinitely many distinct pairs of nonzero integer harmonics with distinct products, nonzero curvature suffices given the full exact Hessian. If r is known, r+1 readings after choosing a nonzero B_k suffice; if there is only a known upper bound R, use R+1 to get exact degree. A finite arbitrary window of frequencies cannot guarantee locating a nonzero curvature coefficient in an unrestricted function; no such bounded search claim is made. From recovered K the first derivative identifies the centered linear sensitivity, and the Hessian identifies all Fourier coefficients of b. If b=0 the assertion does not hold: pure linear responses admit the known filter/profile alias.

If d is C^ℓ and ℓ≥2 is a higher nonvanishing phase derivative, the analogous ℓ-linear data can use all but two nonzero harmonics fixed. They contribute a fixed nonzero factor, leaving the same two-tone polynomial in the remaining pair's product. This gives an exact extension, not a robust high-order experimental inference.

## Limits

The polynomial argument is algebraic and uses calibrated phase and amplitudes, repeated preparations, a finite real first-order cascade and sufficiently exact Hessian values. Central mixed differences with uniform third directional derivative give O(δ + ε/δ²) Hessian error under raw readout noise ε and fixed tones; optimizing δ gives O(ε^(1/3)), but polynomial inversion can amplify errors and no uniform conditioning near zero curvature or multiple roots is claimed. A time delay added to the normalized transfer cannot be identified without an independent absolute phase anchor: simultaneously delay the filtered signal and shift the time-dependent d by the same argument, and the cycle integral is unchanged. Similarly an uncalibrated gain allows a reparametrization of d's pressure coordinate. No standard spectral method is claimed to be novel here.

Run python3 check.py and compare stdout with replay.txt; it checks two distinct exact polynomial reconstructions without an experimental fit.
