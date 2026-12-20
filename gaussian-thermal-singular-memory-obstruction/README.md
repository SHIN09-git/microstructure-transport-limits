# A positive Gaussian thermal relaxation spectrum excludes all constitutive singular memory

Author-checked research note; not peer reviewed. This strengthens the [atomic obstruction](../gaussian-thermal-atomic-diffuse-memory/README.md) to singular continuous measures, without claiming that every absolutely continuous memory passes.

For a nonzero Stieltjes conductivity κ(s)=k∞+∫(s+r)^{-1}dμ(r) with ∫(1+r)^{-1}dμ<∞, consider the same finite Gaussian spot impedance Z=E(w)/κ, w=√(bC)√s/√κ and E(w)=exp(w²)erfc(w), with b,C>0. If Z is Stieltjes then μ is absolutely continuous with respect to Lebesgue measure. The theorem includes a mixture of diffuse memory and arbitrarily small nonzero singular continuous memory.

### Proof

Suppose Z is Stieltjes, and let F=1/Z. This is Pick (nonnegative imaginary part in the upper half-plane) and has a nonnegative Herglotz measure ν on the real s-axis. The function −κ is Pick with measure μ reflected from the rate axis to the negative s-axis; denote its reflection by μ̃. In particular the Herglotz measures of F and −κ have the same sign.

Assume μ̃ has nonzero singular mass. Select a compact real window with positive singular μ̃ mass in its interior. Restrict both measures to a larger finite window, and write Cμ̃ and Cν for their transforms ∫(t−s)^{-1}dσ(t) within the larger window. In the interior of the smaller window, −κ−Cμ̃ and F−Cν are locally bounded up to the real axis, because the omitted transforms and the Herglotz subtractions there are uniformly bounded. For F, use the subtracted tail kernel 1/(t−s)−t/(1+t²), controlled by a constant times (1+t²)^{-1} away from the window. Both finite measures have nonnegative sign.

Apply [Poltoratski's normalized Cauchy transform theorem](https://www.mathnet.ru/php/archive.phtml?jrnid=aa&option_lang=eng&paperid=384&wshow=paper) to the finite sum measure σ=μ̃+ν on that larger window. On σ's singular part, Cμ̃/Cσ and Cν/Cσ have nontangential limits equal respectively to dμ̃/dσ and dν/dσ. In particular at μ̃_s-almost every point in the smaller window, the first limit is strictly positive and the second is nonnegative. Thus Cν/Cμ̃ has a nonnegative finite limit there. Also Im Cμ̃(x+iy)→+∞ along the vertical at μ̃_s-almost every such point: by measure differentiation the symmetric density μ̃((x−y,x+y))/(2y) grows without bound, and the Poisson kernel gives this as a lower bound. These facts hold for singular continuous as well as atomic memory. Bounded backgrounds do not change the resulting ratio limit, so F/(−κ) must tend to a nonnegative number along the vertical.

But |κ(x+iy)|→∞ implies w→0 at these finite x, and F/(−κ)=−1/E(w) tends to −1. This contradicts positivity of both original Herglotz measures. Therefore the constitutive singular measure vanishes.

The analytic ratio theorem is doing essential work here: near a singular continuous component, a mere imaginary-sign expansion is not enough because Re κ and Im κ can have very different sizes. No finite noisy experiment is certified by this proof, and absolutely continuous memory remains only a necessary condition in general.

Replay: python3 check.py | cmp - replay.txt. The checker illustrates why an amplitude-only remainder estimate would not suffice and verifies the sign algebra with exact rational Radon–Nikodym fractions. It is not a formal verification of Poltoratski's theorem.
