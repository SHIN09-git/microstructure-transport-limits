# Isotropizing two directional responses produces exact continuous relaxation bands

Author-checked research note; not peer reviewed. This uses the classical two-dimensional [Keller–Dykhne polycrystal identity](https://doi.org/10.1137/1.9781611977486.ch3) in a quasistatic antiplane/scalar-viscoelastic setting. The result below identifies the complete band density for isotropization of rational directional input responses, rather than claiming a new duality theorem.

Suppose a seed composite in two dimensions has diagonal positive directional moduli k_x(s),k_y(s), each a rational positive relaxation law (Laplace–Carson convention). Make a scale-separated mosaic of orthogonal rotations of this seed with fourfold covariance. Its effective modulus is isotropic, preserving phase fractions, and

    F(s)=sqrt(k_x(s) k_y(s)).

For positive real s, orthogonal rotations preserve the common determinant d(s)=k_x k_y. The reciprocal rotated dual tensor equals the original divided by d, so dual homogenization gives determinant d for the effective tensor; isotropy fixes its positive square root. Equality for all s then follows by analytic continuation. This construction uses a polycrystalline homogenization limit, not guaranteed behavior at an arbitrary finite grain-to-seed scale.

### Relaxation density and atoms after isotropization

Take the product of the two individual principal square roots, since both moduli have nonnegative imaginary part in the upper half-plane. Along the upper cut at s=−λ, at nonzero finite directional moduli, F has positive imaginary part precisely when k_x(−λ),k_y(−λ) have opposite real signs. Its extrinsic spectral density there is

    ρ(λ) = sqrt( −k_x(−λ) k_y(−λ) ) / (π λ),

and zero when the signs agree. The factor λ follows from the convention F(s)=F(0)+∫ s/(s+r)dμ(r) and cut inversion. A pole occurring in just one input gives at worst an integrable square-root singularity (no atom), unless coincident with a zero of the other, which can cancel it further. A shared simple pole gives an atom with mass the geometric mean of the two directional masses. Indeed the leading upper complex product has residue the negative square root of the product of the two negative residues; local spectral inversion then gives that mass. Away from poles and zeros the two traces are analytic, and the only singular terms at the finite endpoints are those just described; thus these bands and atoms account for the full positive measure. This does not imply that a general tensor polycrystal with noncommuting frequency-dependent eigenvectors has this same design geometry.

### A closed-form two-band example at non-half fractions

Consider a scalar two-phase laminate with equal relaxed modulus 1, common local rate r=1, amplitudes 1 and 3, and phase-1 fraction 1/3. Write t=s/(s+1). Its directional inputs are

    k_x=(1+t)(1+3t)/(1+(5/3)t),      k_y=1+(7/3)t.

The normal directional law has a single extrinsic atom at rate 3/8; the tangent direction has none. In the isotropized output, however, the continuous extrinsic spectrum is exactly the two **separated open bands** (1/4,3/10) and (3/8,1/2); its only atom is the shared intrinsic rate 1 with mass √(21/5). These interval endpoints follow by ordering the zeros and poles and comparing signs. Hence not even the number of relaxation bands can be inferred from simply counting the seed's directional atoms. This example is not a phase-interchange, equal-fraction instance.

Replay: python3 check.py | cmp - replay.txt. The rational checker verifies all interval signs and the square of the intrinsic mass.
