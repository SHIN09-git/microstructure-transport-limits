# Weak calibrated thermal anisotropy replaces many spatial ports by two

Author self-check, not a materials fabrication or metrology prescription. The [isotropic periodic model](../electrothermal-bandlimited-spatial-probe-counts/README.md) needs as many independent spatial probes as the maximal thermal eigenvalue shell multiplicity, which can be 24 even for a small 3D band. Here the reference resistance weighting is still bandlimited and unchanged, but the **known homogeneous thermal tensor** can be chosen anisotropic. This identifies the barrier as spectral degeneracy rather than spatial dimension. Changing a scalar heat sink or isotropic diffusivity does not split those degeneracies.

Let r be a real positive trigonometric polynomial with k∈[-K,K]^d∩Z^d, K≥1, on the unit periodic cell. Thermal A=h−div(M grad), h>0 and SPD constant M; heat capacity known. Exact local-heat curves at known positions report the shell evaluations as in the earlier note. Eigenvalues are h+4π² k^T M k.

**Result.** For a generic SPD M arbitrarily close to isotropic, all eigenvalue shells are just {k,−k} except the constant shell. Two calibrated local-heat ports then exactly identify every retained mode; one cannot do so uniformly even with full distributed third-harmonic information as well. There is also an explicit finite-band SPD choice with a conservative minimum pole separation. The ability to find a mathematical M does not prove we can modify a real specimen's thermal tensor without simultaneously changing the unknown profile, and resolving many close poles remains a finite-band noise barrier.

## Why anisotropy separates the shells

For k≠±l, matrices kk^T and ll^T are distinct. Equality of their quadratic energies imposes one proper linear hyperplane on symmetric M. There are finitely many for a finite band (countably many if ignoring bandlimit); generic tensor choices, even inside any small open SPD neighborhood, avoid these hyperplanes. Inversion symmetry k↦−k persists for every constant real thermal tensor, explaining the few unavoidable pairs.

Constructive finite-band choice: list p=d(d+1)/2 index pairs i≤j; fix base B>4K²+1 and assign weights B^ell, ell=0,...,p−1. Let W=sum B^ell, with E the symmetric tensor satisfying

    k^T E k = W^(-1) ∑_(i≤j) B^ell(i,j) k_i k_j

(off-diagonal matrix entries are half the corresponding assigned coefficient). For k≠±l the integer digits of the difference, bounded in absolute value by 2K², cannot cancel by the dominance of the leading base-B term, so |k^TEk−l^TEl|≥1/W. Also ||E||≤1 since each |u_i u_j|≤||u||² and weights sum to W. Set M=κ I+δ E with 0<δ≤κ/(4K²). The matrix is positive definite. Different |k|² shells retain a separation of at least κ−2δK²≥κ/2 (using |k_i k_j|≤K²); within one former shell, differences are ≥δ/W. Thus the physical eigenvalue separation has lower bound 4π² min(κ/2,δ/W). This construction is radius-band dependent and the minimum separation may be tiny when δ is small; it is not a stable-residue-recovery theorem.

## Two ports recover each unavoidable phase pair

At x=0 record the real part of rhat_k; at another x record Re(rhat_k exp(2πi k·x)), because the paired shell has just k,−k. Choose x with no k·x in (1/2)Z over retained k≠0, so the corresponding sine factors are nonzero. A constructive rational choice uses the integer-base vector v from the [isotropic note](../electrothermal-bandlimited-spatial-probe-counts/README.md), for which all k·v are distinct, and x=v/P mod 1 with P>2 max_k |k·v|. This also gives |sin(2π k·x)|≥sin(π/P) by the distance from the possible sine zeros, so phase decoding itself has a finite explicit conditioning bound. It does not control the separate spectral step through potentially crowded poles. At one fixed labeled port a sine mode centered at that port is invisible regardless of the anisotropic tensor, and adding/subtracting a small copy leaves Fourier powers equal, proving the lower bound even with distributed self-heating V3.

Run `python3 check.py | cmp - replay.txt`. Exact finite integer checks demonstrate the ±-pair shells and the two-site sine condition in 2D and 3D. No thermal hardware experiment was undertaken.
