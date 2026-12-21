# Through-slab rays can miss a strictly different finite electrostatic conductivity

Research stage; author-side analytic and exact-arithmetic check. For a finite rectangular specimen there are two different statements:
1. If only rays that enter the bottom and exit the top are accepted, **every** such transmitted phase line integral agrees for the pair below, at every angle, but the genuine fixed-contrast finite-box electrode conductivities are different.
2. If side-entry and side-exit rays are also acquired at a bounded set of slopes, they can distinguish the pair. Their signal, in detector-area-normalized L², is at most C sqrt(U/L) at lateral size L and maximum slope U; the contact-free electrode conductivity difference is independent of L.

This is a precise clipping/normalization obstruction, not nonuniqueness of the conventional full Euclidean Radon transform with compact support. No real acquisition geometry or clinical claim.

## Specimen and rays

Let D_L=(0,L)²×(0,1), L a positive integer. Both conductivity fields are 1 on the bottom half before deformation. Partition the top half into six slabs of width 1/12, in upward order with conductivities
```
A=(2,2,1,2,1,1), B=(2,1,1,2,2,1).
```
Shift only the common interface z=1/2 to 1/2+t cos(2pi x). For |t|<1/24 all interfaces stay separated. Mean phase-a fraction is exactly 1/4 because L integer and the displacement has zero mean. Both have the same boundary geometry along the bottom and top. In the two cases the phase difference g(z) is the same as before deformation: it is +1 on the second upper slab, −1 on the fifth and zero elsewhere. Thus any ray wholly through the specimen from z=0 to z=1 has zero line-integral difference, with the constant Euclidean line-length factor included if desired.

For all parallel rays at a single slope vector u with ||u||∞≤U, parameterize by bottom-plane intercept r. Divide out the known common line-length factor. The difference is integral over 0≤z≤1 of g(z) 1_{r+uz∈(0,L)²}. Its magnitude is ≤1/12, because its positive and negative parts occupy intervals of length 1/12 each. For L≥2U the set where the difference is nonzero is included in [−U,L+U]² minus [U,L−U]², of area 8LU. Accordingly its normalized detector l² continuum norm (ordinary L² divided by L) is at most sqrt(8U/L)/12 per tilt; under any probability weighting of these tilts the same RMS bound holds. This explicitly locates the lost information at the cropped lateral boundary. It does not say the raw unnormalized side-ray signal vanishes.

## Genuine electrode experiment in the mathematical model

Solve the finite-box scalar conductivity equation with voltage 0 at x=0 and L at x=L, insulated y- and z-faces. The energy per specimen volume is the x conductivity for unit nominal applied field. To compute it use the x-periodic unit-cell corrector with insulating top and bottom. It is y-independent; reflection symmetry a(−x,z)=a(x,z) forces the periodic corrector odd in x (choose zero mean). It therefore has zero trace at every integer x, so restriction of its periodic extension to D_L has the prescribed electrode voltages, all insulation conditions, and by energy minimization is exactly the finite-box solution. Thus the finite-box conductivity is independent of L, not inferred from a homogenization limit.

Put k=2pi. The corrector argument of the [missing-axis conductivity witness](../ct-missing-axis-conductivity-obstruction/README.md) also holds with insulating top/bottom: the weak forcing of phi_t/t is the moving-interface sine trace, and replacing it by the flat trace costs ≤k sqrt(|t|) ||grad(test)||₂. The reference solution is (up to sign) (k/T) sin(kx)v(z), where v is fixed to one at z=1/2, has Neumann ends at 0 and 1, and minimizes the weighted vertical energy integral a_0(v'^2+k²v²). The finite-box response is 5/4−t²[k²/(2T)+O(sqrt(|t|))]. On the common bottom layer the input impedance divided by k is tanh(k/2). On the upper stack let q=exp(k/12), with transfer matrix M as in the linked witness; the Neumann far endpoint gives input impedance divided by k equal to M_10/M_11. The exact cross-product difference of the two upper impedances has numerator
```
M_A,10 M_B,11−M_B,10 M_A,11 =
3(q−1)^3(q+1)^3(q²+1)
 * (81q^12+90q^10+183q^8+92q^6+183q^4+90q²+81)/(1024q^10)>0 .
```
Thus T_A>T_B. The rational interval checker gives the deficit coefficient difference k²/(2T_B)−k²/(2T_A)>1/10.

Here is one fixed finite amplitude. T≥2k tanh(k/2)>k by comparison with homogeneous conductivity 1. In each bin v is a hyperbolic interpolant with endpoint values 0≤v≤1, yielding |v'|≤k coth(k/24)<5k since every bin is at least 1/12 thick; hence ||grad phi_1||∞≤6k<42. Coercivity and a changed region of measure ≤2|t| give ||grad(phi_t/t−phi_1)||₂≤70 sqrt(|t|). For |t|≤1/4900 the normalized field norm is ≤43, so the energy coefficient error is ≤2·70·85 sqrt(|t|)+3528|t| <16000 sqrt(|t|) separately for each field. Taking t=10^-12 gives
```
K_xx,A−K_xx,B > 0.06 t²
```
for every integer L≥1, independently of which additional side rays are recorded. This very small amplitude is a conservative proof witness, not proposed as a measurable laboratory separation. For full rays the two records approach each other only in the stated area-normalized noise metric.

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. The replay certifies transfer algebra and finite coefficient, not instrument noise or contact physics.
