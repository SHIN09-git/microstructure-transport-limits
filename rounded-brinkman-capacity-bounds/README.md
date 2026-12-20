# Certified bounds on the rounded-checkerboard bending capacity

Author-checked rational enclosure of one trial and analytical lower bound, not an independently reviewed paper or numerical solution of the capacity minimizer. The capacity G is the whole-plane Hessian energy for unit value jump between the two opposite penalized quadrants outside the unit disk, as in the [rounded Brinkman checkerboard crossover](https://github.com/SHIN09-git/microstructure-transport-limits/blob/c70230e7c1811bf041ac94584424b678e6a9d501/rounded-brinkman-checkerboard/README.md). The explicit certified bounds are

    6 ≤ G ≤ 13.681806,

so the geometric opening term τ²/G lies between τ²/13.681806 and τ²/6 in that leading formula. These estimates are in normalized mathematical units.

## Slicing lower bound

Use coordinates (s,t) rotated to put the bisector of the two opposite constrained sectors along s. At each fixed t the prescribed constant starts on both sides of the free interval |s|<a₀(t), where a₀(t)=max(|t|,sqrt((1−t²)_+)). The one-dimensional function has unit endpoint difference and zero endpoint derivatives because it is constant beyond those endpoints. The cubic Hermite minimizer for squared second derivative on an interval of length 2a₀ has cost 12/(2a₀)³. For almost every t the slice statement follows from local H² and the constant open sectors. Integrate the bound on |U_ss|²:

    G ≥ ∫_R 3/(2 a₀(t)^3) dt
      = 3 [∫_0^(1/√2) (1−t²)^(-3/2) dt + ∫_(1/√2)^∞ t^(-3) dt] = 6.

## Explicit H² test and compact quadrature

Take a(t)>0 with

    a² = [t⁴−t²/3+2/3]/(1+t²).

It is a smooth minorant of a₀² in squared width: equivalently a²=t²+(2/3)(1−2t²)/(1+t²). For t²≤1/2 compare with 1−t²; for t²≥1/2 compare with t². Therefore the function equal to f(s/a(t)) on |s|≤a(t), with f(ξ)=(3ξ−ξ³)/4, and continued constantly to ±1/2 outside, is admissible. Values and first derivatives match on both moving transition curves because f'(±1)=0. Integrating its Hessian square over s gives

    3 [2 a²(a'')²−2 a(a')²a''+11(a')⁴+42(a')²+35] / (70 a³).

For instance U_ss=f''/a², U_st=−(a'/a²)(f'+ξ f''), and U_tt=(2(a')²/a²−a''/a)ξf'+((a')²/a²)ξ² f'', which integrated as U_ss²+2U_st²+U_tt² gives the formula. To integrate in t without an unbounded tail, use y=t/sqrt(1+t²). Write

    D=2/3−(5/3)y²+2y⁴,    P=(1−y²)D'/2+yD,
    B²=P²/D,    H=(1−y²)(P'−P D'/(2D)).

Here a'=B and a a''=H in the transformed variable, and P'=(1−y²)D''/2+D. The energy is twice the [0,1] integral of

    3 [2H²−2B²H+11(B²)²+42B²+35]/(70 D sqrt(D)).

The supplied script encloses this nonnegative integrand on each rational interval by interval addition, multiplication, division of positive denominators and integer-root bounds on sqrt(D). It then accumulates lower and upper rectangle sums with outward rounding. On 4096 cells the upper bound of the trial is below 13.681806. The printed lower bound of that quadrature bounds only the trial's energy, **not** G; the universal lower bound used here is the slice result 6.

Run `python3 check.py | cmp - replay.txt`. The enclosure uses fractions and integer square roots only, with final comparisons in exact rational arithmetic. It does not estimate the true G to six digits or solve for its minimizer.
