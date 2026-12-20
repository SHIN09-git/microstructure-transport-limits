# Sharp two-reading affine transport intervals at fixed porosity

Author-side derivation. The [geometric spectral response](../separator-affine-spectral-prediction/README.md) proved the positive pole measure and separate bounds. Here the pore budget, straight-through area and the second response are imposed **simultaneously**. The resulting two-atom formulas are sharp over the periodic model closure, not an empirical calibration or a prediction under non-affine pore closure.

## Normalization and feasible data

Use the prior notation F(t) for the through-plane normalized conductivity at squared thickness factor t, H=F(0+), and A the volume-averaged local conductivity. Assume M=A−H>0; if M=0 the response is the constant H. Fix 0<t₀<1 and define
     
     a=(F(1)−H)/M,      b=(F(t₀)−H)/M,
     f_t(u)=t u/[1−(1−t)u],    0≤u≤1.
     
In the positive-pole representation, put u=1/(1+p), and add probability mass at u=0 if needed to fill the unused conductivity budget M. Then normalized data are E u=a and E f_(t₀)(u)=b. In particular (0≤a≤1) and (f_{t₀}(a)≤b≤a). This is a sharper compatibility test than using just t₀ a≤b. The analysis concerns a whole membrane area or a representative periodic geometry under the stated affine transport mapping, not apparent geometry from one resistance ratio.

For 0<a<1 and feasible b, put c=1−t₀, and define
     
     u_L = [1−t₀ a/b]/c,       u_U = (a−b)/[c(1−b)].
     
Then a≤u_L≤1 and 0≤u_U≤a. Form the two probabilities with means a:
     
     P_L: mass a/u_L at u_L, remaining mass at 0;
     P_U: mass (1−a)/(1−u_U) at u_U, remaining mass at 1.
     
Both match b exactly. For t<t₀ the sharp interval for [F(t)−H]/M is
     
     [ E_(P_L) f_t(U),  E_(P_U) f_t(U) ] .
     
For t₀<t<1 their order reverses. At t=t₀ or 1 the values agree by construction. At a=0 or 1 the probability is a point mass, and at b=f_(t₀)(a) the point mass at a is forced. At b=a the endpoint mixture is forced in the abstract closure. Endpoint formulas follow by limits. If the readings have rounding intervals, optimize over those intervals as well; a nominal sharp interval does not make noisy readings exact.

## Proof of sharpness as a moment bound

For t∈(0,1) different from t₀, interpolate f_t by (g(u)=A_0+A_1u+A_2 f_{t₀}(u)). Match the value at 0 and value/derivative at u_L for the first distribution, or value/derivative at u_U and value at 1 for the second. Away from the degenerate endpoint cases, each interpolation is nonsingular: a nonzero member of span(1,u,f_(t₀)) with the prescribed zero and double zero would contradict Rolle's theorem by the strict sign of f_(t₀)''. Write d=1−t. Clearing the positive denominator ((1-cu)(1-du)) in f_t−g leaves a cubic polynomial, respectively
     
     κ u (u−u_L)^2,      or      κ (u−1)(u−u_U)^2 .
     
At u=1/d its value is (t u(1-cu)), since all interpolation terms vanish there after clearing the denominator. Thus κ has the sign of d−c=t₀−t in both cases. On [0,1] these are opposite one-sided bounds by g. Integration depends on g only through a,b; equality holds for the matching two-atom distribution. This proves the sharp formulas, and the limiting cases follow either by continuity or equality in Jensen.

## Realizing the sharp closure

Each positive finite pole p=(1−u)/u is implementable by a tilted pore laminate in a chamber independent of the other chambers, up to rational periodic slopes. Chamber fluid volume fixes its contribution to ν, and straight vertical channels are reserved for H. For zero transverse current, pair chamber tilts of opposite sign to cancel the mixed conductivity entries. Remaining pore area assigned to u=0 can be placed in horizontal layers or isolated pores with zero through-plane contribution. An atom at u=1 in the *residual* measure is understood as arbitrarily near-vertical, nonvertical pores: its finite-t response approaches the limit without changing the prescribed H. For strictly interior moment data, one can move an endpoint pole slightly into the interval and vary the other pole and mass continuously to match both nondegenerate moments; alternatively approach the quoted point and its input summaries together. Thin insulating chamber partitions may be taken arbitrarily narrow, and pore budgets are volume fractions, not chamber counts. Thus the one-sided moment optima are sharp in the closure of the stated geometry family. This is not a claim that a prescribed commercially manufactured pore network can attain every endpoint.

As a consequence, for two measurements no ad hoc spectral fit is needed to obtain the smallest ideal prediction interval consistent with the pore budget and affine model. Outside that model class there is no such implication.

Run `python3 check.py | cmp - replay.txt` for exact rational reconstruction of both measures, interpolation sign checks, and a numerical illustration of the sharper interval.
