# A quantified checkerboard crossover at the critical conductivity contrast

Analytic note, author self-check. Extends the [periodic checkerboard activation and exponents](../grain-periodic-checkerboard-exponents/README.md) by bounding the actual mode amplitude without a mesh solve and obtaining a joint contrast–resistance crossover. The phase contrast and boundary resistance are mathematical model parameters, not fitted material values.

## Explicit activation bracket

Take the same macroscopic loading e=(1,1), and use rotated and dilated coordinates a=x+y, b=x−y. Reflection and translation reduce the perfect-contact periodic solution to the square 0<a,b<1 with Dirichlet values 0 and 1 on a=0,1, and zero Neumann data on b=0,1. Its conductivity is k in a>b and 1 in a<b. This follows from the already established periodic strip symmetry in a and the reflections about b=0 and b=1; the latter is the first one followed by the tangent period shift of b by 2. In these coordinates the radial distance is √2 times the physical radial distance.

Let θ measure angle from b=0 inside that quadrant, let (alpha=lambdaπ/4) where (	analpha=k^{-1/2}), and normalize the lowest angular mode by Φ(0)=1:
     
     Φ(θ)=cos(λθ) for θ≤π/4,
     Φ(θ)=sqrt(k) sin[λ(π/2−θ)] for θ≥π/4.
     
Let A_ab be the singular coefficient in the (a,b) radius. The homogeneous function U=(ho_{ab}^lambda Φ) is a global subsolution after division by (2^{lambda/2}cosalpha). On a=0 it vanishes and on a=1 its maximum is its value at (1,1): in the high sector this is Re(a+i b)^λ, increasing in b. On b=0 it has zero normal derivative. On b=1 it is (sqrt k,Im(b+i a)^lambda) in the low sector; its outward b derivative is nonpositive since λ−1<0. The internal transmission conditions are those of the mode. Consequently comparison with the mixed-boundary perfect-contact solution proves the lower bound by taking the small-radius limit. Formally the singular origin contributes no boundary term to the comparison, by the same finite-energy/trace argument as before.

For the upper bound evaluate the angular first-mode coefficient on the radius-one arc in the (a,b) quadrant. The exact solution takes values in [0,1]. The coefficient is at most (int k(	heta)Φ/int k(	heta)Φ²=4/(piλsqrt k)): the numerator is (sqrt k/λ), the denominator kπ/4. Thus in physical radius the amplitude A obeys
     
     (cos α)^−1 ≤ A=2^(λ/2) A_ab ≤ 2^(λ/2)·4/(πλ√k).
     
The magnitude of each of its four normalized-mode ray flux factors is (kλ/sqrt{k+1}). The actual periodic logarithmic prefactor, continued as an amplitude factor at nearby k, is
     
     P(k) = A(k)^2 k² λ(k)^2/(k+1).
     
Therefore
     
     k λ² ≤ P(k) ≤ 2^λ 16k/[π²(k+1)] .
     
At (k_c=(1+sqrt2)^2), λ=1/2 and P(k_c) lies strictly within the outward numerical interval [1.457106,1.956888] (the rational/trigonometric bounds themselves are displayed above). This is a bound on the actual bulk coefficient, not an assertion of its exact numerical value.

## Joint near-critical law

Let k vary over a fixed small compact neighborhood of k_c, so λ stays in a compact subinterval of (0,1). Uniformly as r↓0,
     
     K_k(0)−K_k(r)
       = P(k) r [1−r^(2λ(k)−1)]/[2λ(k)−1] + O(r+r^(2λ(k))),
     
where the quotient is log(1/r) at λ=1/2. This formula isolates the active tip contribution and is not a replacement for the exact fixed-k coefficients away from the critical neighborhood: for fixed λ>1/2 the O(r) can contain regular first-order interface response, and for fixed λ<1/2 the O(r^(2λ)) can contain part of the main coefficient.

To prove the uniform estimate, the modal expansion on a fixed small arc has uniformly bounded input and positive contrast bounds. After shrinking the arc radius by a fixed factor, the higher angular modes have uniformly summable differentiated series; the next active exponent is 4−λ and the first swapped-corner exponent 2−λ>1. This bounds the higher flux part by a positive power near both corner types, uniformly in k. Along the remaining straight interfaces it is smooth locally with bounded L² norm by elementary straight transmission regularity at fixed contrast (one may reflect the constant-coefficient half-plane fields). In the variational correction identity split at the physical radius r. Inside, a rescaling and the local trace control from the ray proof spend at most O(r^(2λ)) of the optimal energy change. The Hölder exponents can be held fixed since λ is bounded below. Outside, completion of the square along each ray bounds the contribution by (rint_r^{R}|F|²). The mode integral equals (A²sum c_i²,rint_r^{R}ho^{2λ−2}dho), and changing R to 1 or adding the regular terms changes only O(r), uniformly. For the matching lower bound, assign one-sided angular trial jumps (r A c_iho^{λ−1}) between 2r and R/2, and taper in the two end annuli. The omitted jump benefit at the tip is O(r^(2λ)), the angular and radial bulk cost is bounded by (C r²int_r^Rho^{2λ−3}dho=O(r^{2λ})) since λ is bounded away from one, and the other errors are O(r). This proves the two-sided formula after the periodic normalization.

In particular put (z=(2λ(k)−1)log(1/r)). For bounded z, the scaled crossover holds with a uniform error:
     
     [K_k(0)−K_k(r)]/[r log(1/r)]
       = P(k_c)·(1−e^(−z))/z + O(1/log(1/r)).
     
Use value one at z=0. Indeed periodic perfect-contact solutions are Lipschitz in k in H¹ on this compact contrast interval by the energy estimate for their difference (the coefficient difference is |k−k_c| and ellipticity is uniform). Taking the trace on a fixed interior arc and using the smooth angular mode gives a Lipschitz A and hence P. Since bounded z requires k−k_c=O(1/log(1/r)), replacing P(k) by P(k_c) incurs the displayed error. The coefficient bounds above make this a quantitative model prediction on the entire transition, not just three separate pointwise regimes.

## Replay

Run `python3 check.py | cmp - replay.txt` for the exact expression of the bounds and stable numerical evaluation of the crossover factor. The decimals represent enclosures of an analytical inequality; no material data or interfacial resistance calibration were used.
