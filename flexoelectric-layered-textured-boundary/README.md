# One analytic texture resolves a layered flexoelectric profile, only logarithmically in noise

Research draft, author self-checked; no independent review, experimental data, or actuator precision claim. The [finite-smooth-loading obstruction](../flexoelectric-finite-smooth-boundary-no-go/README.md) applies to unrestricted multidimensional g. Here g depends **only on depth**, a strict prior in a laterally periodic slab; one analytic loading has infinitely many known lateral Fourier components. Both boundary flux maps, not two scalar readings, are observed. This is the same fixed transverse constitutive convention, not a statement about physically isolating a microscopic coefficient; see [Dreyer, Stengel and Vanderbilt](https://doi.org/10.1103/PhysRevB.98.075153).

**Model.** Work on (R/2πZ)^2×(0,L) with constant known permittivity absorbed into units and zero electric Dirichlet potentials at z=0,L. The unknown contrast g(z) vanishes in known collars of positive thickness δ<L/2 at both faces. Compute φ with −Δφ=div[g(z) T(u)], T=Δ−∇div. Choose one displacement through T(u)=V=e_z f(x), f(x)=∑_(n≥1)e^(-σ n) cos(nx), σ>0 fixed. Indeed V is divergence free and u=e_z Δ_x^(-1) f is a smooth periodic prescribed displacement. The two measured maps are the signed z-derivatives of φ on the faces (outward signs are known).

**Result.** Exact maps in this one experiment identify the entire L² layered contrast. Under deterministic noise ≤ε in L² on the union of the two faces, the minimax L² reconstruction error over a bounded H^r collar-supported class, any fixed integer r≥1, is of order [log(1/ε)]^(-r). For a nontrivial small neighborhood of a fixed positive baseline, the same lower bound holds among positive total coefficients. A finite subset of the lateral Fourier harmonics cannot identify arbitrary layered g. This does not use a discrete-layer prior or claim that actual electrodes can recover the exponentially small high texture harmonics.

## Exact moment identity and upper bound

Use n-th cosine coefficients (fixed consistent normalization) f_n=e^(-σn), d_0=φ_n′(0), d_L=φ_n′(L). The solution of (−∂_z²+n²)φ_n=f_n g′ has Green identities
     
     d_0 = f_n n/sinh(nL) ∫ cosh[n(L−z)]g(z)dz,
     d_L = f_n n/sinh(nL) ∫ cosh(nz)g(z)dz.

Indeed the bottom test is sinh[n(L−z)]/sinh(nL), the top test sinh(nz)/sinh(nL); integrate their pairings with g′ by parts using the collars, and apply the known top sign. Hence for n≥1
     
     ∫ e^(n z)g dz = [e^(nL) d_L − d_0]/(f_n n),
     ∫ e^(−n z)g dz = [d_0 − e^(−nL)d_L]/(f_n n).

Set y=e^z and q(y)=g(log y) on [1,e^L]. The first family is exactly every polynomial moment ∫y^(n−1)q(y)dy, so establishes uniqueness. With noisy maps each cosine coefficient error is ≤Cε, so recovering moments through degree m incurs at most C ε exp(C_0 m) for fixed L,σ.

For identification in L², expand in orthonormal Legendre polynomials on the fixed interval. The coefficients of the first m basis polynomials in monomials are bounded by exp(C_1 m) (e.g., by the Legendre recurrence after affine rescaling). Thus the projection of a data-consistent difference has L² at most C ε exp(C_2 m). The projection error is O(m^(-r) M) for an H^r prior of size M: make the usual cosine parametrization y=c+d cosθ, extend the pullback evenly to a smooth periodic Sobolev function, and truncate its Fourier cosine series. The collar supports keep the change of variables nonsingular wherever q need be nonzero, so H^r is preserved up to fixed constants; the cosine truncation is a polynomial in y and its L² error bounds the Legendre best approximation. Choosing m a sufficiently small multiple of log(1/ε) gives the bound (constructively, fit low Legendre coefficients with the recovered moments). The two coordinate L² norms are equivalent on this fixed slab.

## Lower bound against stronger exact processing of the measurements

Use a fixed compact interior subinterval inside the allowed nonzero zone. For N large tile it with M=4N+2 disjoint cells of length proportional to 1/N and place identical translated rescaled nonnegative C∞ bumps inside. Choose a vector of amplitudes in [−1,1]^M in the nullspace of the 2N real conditions ∫e^(± n z)g=0, 1≤n≤N. A vertex of the cube section has at least M−2N saturated entries (otherwise a null direction supported on unsaturated entries moves both ways), so after scaling the whole perturbation by c N^(-r), it has L² size at least c′ N^(-r) while its H^r norm is bounded (disjoint supports and derivative scaling). Its depth support remains separated from the faces by δ. The first N modes of both boundary outputs are then exactly zero. At n>N each flux coefficient is bounded by C |f_n| n e^(-nδ)||g||_(L¹), since the cosh/sinh ratios away from the faces have that decay. The entire boundary L² norm is O(e^(-c_0 N)) for fixed σ,δ>0. Take N proportional to log(1/ε) with sufficiently large constant so the two opposite profiles give a common noise-compatible measurement. Their L² separation has the claimed order. With exactly finitely many texture modes, the same nullspace method gives nonzero profiles with exactly equal full boundary maps, without invoking noise.

Run python3 check.py | cmp - replay.txt for the hyperbolic-to-moment identities at exact rational transformed coordinates. This is an analytical layered prior result with a synthetic texture, not a measured-material estimate.