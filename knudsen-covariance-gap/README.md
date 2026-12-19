# How many collision lags predict Knudsen diffusion once mixing is certified?

**Author-self-checked mathematical note.** Finite observed flight histories need not determine Knudsen transport without further assumptions ([earlier counterexamples](../knudsen-finite-flight-histories/README.md)). A positive result is available for the **asymptotic covariance per stationary collision** if the projected wall chain has a certified spectral gap and the flight displacement has finite second moment. The lag count in the ideal exact-covariance model is of order
\[
       \gamma^{-1/2}\log\big((\gamma\,\text{tolerance})^{-1}\big)
\]
up to scale factors, rather than the elementary \(\gamma^{-1}\) expansion. The improved exponent uses polynomial readout of exact lag covariances; under noise some coefficients can amplify errors, and an explicit accounting is given below. This is not a claim that the same collision count suffices with an uncalibrated noisy instrument, nor a direct estimate of the finite-slab permeability or flux. A conversion to continuous-time diffusion or finite-slab transport requires its separate suspension/homogenization hypotheses, such as those in [Comets–Popov–Schütz–Vachkovskaia](https://arxiv.org/abs/1004.1206). We do not silently make that conversion.

The familiar jump covariance identity goes back to Green–Kubo-type analysis; [Russ (2009), Eq. (2)](https://doi.org/10.1103/PhysRevE.80.061133) writes the inter-jump correction in Knudsen pores. The Chebyshev expansion used here is classical. The combination below supplies an explicit finite-lag bracket, a sparse geometry route to a sufficient spectral-gap certificate, and a lower example for reversible marked-chain **second-order** observations.

## 1. Observable moments and the expansion

Let \(P\) be the stationary reversible projected chain on the periodic wall with invariant law \(\pi\). A flight is marked with its lifted displacement \(D_j\in\mathbb R^d\); time reversal negates and reverses the displacement marks. Assume \(\mathbb E|D_j|^2<\infty\), which rules out an uncontrolled infinite-horizon second moment. Let
\[
 C_q=\mathbb E[D_0D_q^{\mathsf T}],\qquad
 m(x)=\mathbb E[D_0\mid X_0=x],\qquad M=\mathbb E_\pi[m\,m^{\mathsf T}].
\]
Stationary reversal gives mean zero and \(\mathbb E[D_0\mid X_1=x]=-m(x)\). The chain property with marked transitions then gives the symmetric identity
\[
        C_q=-\langle m,P^{q-1}m\rangle_\pi\quad(q\ge1),\qquad M=-C_1.
\]
Here the bracket with vector \(m\) is a matrix of scalar \(L^2\) products. The covariance per collision \(V\) of many flights is
\[
       V=C_0-2\langle m,(I-P)^{-1}m\rangle_\pi .
       \tag{1}
\]
For example the \(n\)-step normalized covariance uses the spectral multiplier
\[
      \sum_{q=1}^{n-1}(1-q/n)\lambda^{q-1}
     ={1\over 1-\lambda}-{1-\lambda^n\over n(1-\lambda)^2}.
\]
On the mean-zero space with spectral range contained in \([-1,1-\gamma]\), \(\gamma>0\), the second term is uniformly \(O(1/(n\gamma^2))\), which proves (1) without assuming an absolutely convergent covariance sum or excluding \(-1\). No diffusion CLT is required for the covariance result.

Take \(0<\gamma\le1\) as a certified lower bound on the right spectral gap. Set \(a=1+\gamma/2\), \(b=1-\gamma/2\), \(t=(\lambda+\gamma/2)/b\), and
\[
      q_\gamma={\sqrt2-\sqrt\gamma\over \sqrt2+\sqrt\gamma}.
\]
Then \(t\in[-1,1]\), \(1-\lambda=a-bt\), and the Poisson-kernel/Chebyshev expansion gives
\[
 {1\over1-\lambda}
  ={1\over\sqrt{2\gamma}}\left(1+2\sum_{j\ge1}q_\gamma^jT_j(t)\right).
\]
Let \(p_n(\lambda)\) be its degree-\(n\) truncation, written \(\sum_{\ell=0}^n p_\ell\lambda^\ell\). Since \(|T_j|\le1\), its uniform error is at most
\[
     e_n={2q_\gamma^{n+1}\over \sqrt{2\gamma}(1-q_\gamma)}.
\]
From the first \(n+2\) successive flights (to know \(C_{n+1}\)), the directly computable matrix
\[
 W_n=C_0+2\sum_{\ell=0}^n p_\ell C_{\ell+1}
\]
therefore satisfies the simultaneous directional certificate
\[
                 W_n-2e_n M\ \preceq\ V\ \preceq\ W_n+2e_n M.
                 \tag{2}
\]
This is an order-two matrix bracket, not a signed estimate of the absolute phase mixing time. The previously observed \(C_1\) supplies the entire matrix \(M\). It is unnecessary and generally invalid to replace a negative lower matrix by its positive-part projection in Loewner order; scalar directional variances may always be bounded below by zero.

If covariance error is only known in operator norm, \(\|\widehat C_h-C_h\|\le \epsilon_h\), add the scalar identity uncertainty \(\epsilon_0+2\sum |p_\ell|\epsilon_{\ell+1}\) to the two sides, and replace \(M\) in the radii by the certified upper \(-\widehat C_1+\epsilon_1I\). The monomial coefficients can be large: precise second moments, not just the size of the dataset, determine usable \(n\). An alternative is the slower but positive stable polynomial obtained through \(L=(I+P)/2\): \((I-P)^{-1}=\tfrac12\sum L^j\), using binomial averages of \(C_h\) with nonnegative weights and a remaining covariance tail at most \(2(1-\gamma/2)^{n+1}M/\gamma\) in (2)'s units.

## 2. How sparse certified visibility can bound the missing gap

This step needs **uniform** geometry information, not an unverified average from trajectory counts. Partition the wall state into cells \(B_i\) of known stationary masses \(\pi_i>0\). For a selected set of unordered patch pairs, certify a density lower bound \(s_{ij}\ge0\) for the reversible kernel \(L^h(x,dy)\) relative to \(\pi(dy)\), for almost all \(x\in B_i,y\in B_j\); hold the unmeasured pairs at zero. Such bounds can come from a finite sequence of actual visible-patch links with incidence/area minima, and lazy holding allows padding paths to a common \(h\). Use \(w_{ij}=s_{ij}\pi_i\pi_j\) and define the finite weighted patch graph gap \(g_{\rm patch}\) by \(\sum_{i<j}w_{ij}(f_i-f_j)^2\ge g_{\rm patch}\operatorname{Var}_{(\pi_i)}(f_i)\).

The block Jensen/variance identity proves
\[
 \langle f,(I-L^h)f\rangle
 \ge \sum_{i<j} w_{ij}(\bar f_i-\bar f_j)^2
       +\sum_i\left(w_{ii}+\sum_{j\ne i}w_{ij}\right)
                           \operatorname{Var}_{\pi(\cdot\mid B_i)}(f).
\]
Thus \(g_h=\min\{g_{\rm patch},\min_i(w_{ii}+\sum_{j\ne i}w_{ij})/\pi_i\}\) is a Poincaré bound for \(L^h\). The inequality \(1-\lambda^h\le h(1-\lambda)\), \(0\le\lambda\le1\), then gives the admissible right gap \(\gamma\le2g_h/h\) for \(P\) (take also \(\gamma\le1\)). Every cell must receive such evidence; unobserved possible isolated regions or unresolved grazing may invalidate the premise. This simple density proof uses standard reversible comparison/decomposition ideas, e.g. [Madras–Randall](https://randall.math.gatech.edu/r-factor.pdf); it does not assert all chambers have an easy uniform gap. Neck-limited gap certificates can be tiny, even if one-flight observables are measured perfectly.

**A real geometry calibration.** For a straight circular tube of radius \(R\) with axial period \(2R\), choose the nearest axial image (separation at most \(R\)). If endpoint azimuths differ by at least \(\pi/3\) on the circle, the chord has two inward dot displacements at least \(R/2\) and length squared at most \(5R^2\); its projected kernel relative to normalized wall area \(4\pi R^2\) is at least \(1/25\). For any pair of endpoints there is an azimuth set of normalized mass at least \(1/3\) separated by \(\pi/3\) from both (remove their two neighborhoods). Therefore \(P^2\) dominates uniform wall probability with density at least \(1/1875\), giving a right gap for \(P\) at least \(1/3750\). The actual axial drift \(m\) vanishes by reflection of the axial direction. In polar angle \(\theta\) about the axis and transverse azimuth \(\beta\) relative to the inward radial direction, the Lambert density is \(\sin^2\theta\cos\beta/\pi\), \(D=2R\cot\theta\cos\beta\). Direct integration gives \(C_0=8R^2/3\), mean free flight duration \(2R\) at speed one, and zero lag corrections here. This example calibrates the gap procedure and the collision normalization; it is not a new cylindrical transport law.

## 3. What is actually necessary in a broader second-order model

The exponential order also has a lower explanation when **only second-order lag covariances** and a right gap are assumed, for general reversible marked chains rather than a claimed family of Knudsen billiards. Set \(a_0=1-\gamma\in(0,1)\), and compare two latent laws on \([0,\pi]\),
\[
 d\mu_\pm(\theta)=(1\pm\cos((n+1)\theta))\,d\theta/\pi.
\]
They match all powers of \(\lambda=a_0\cos\theta\) through \(n\). Their inverse-moment difference is exactly \(2q_0^{n+1}/\sqrt{1-a_0^2}\) with \(q_0=a_0/(1+\sqrt{1-a_0^2})\), by the same Chebyshev expansion and cosine orthogonality.

For an explicit reversible realization, append an independent uniform sign \(s\in\{-1,1\}\). Each step resets \((\theta,s)\) from its stationary law with probability \(\gamma\); otherwise keep \(\theta\) and update the sign with conditional mean \((\cos\theta)s\) (the symmetric two-state kernel). On signed functions of \(\theta\) this has eigenvalue multiplier \(\lambda\); reset gives gap at least \(\gamma\) on all mean-zero functions. Let \(f(\theta,s)=s/(1-\lambda)\), and mark a jump from \(x\) to \(y\) with \(f(x)-f(y)+\xi\), where \(\xi\) is independent symmetric centered noise. Time reversal negates the law of the mark, and \(m=s\). Its gradient term contributes \(2\int(1-\lambda)^{-1}\,d\mu_\pm\) to \(C_0\). Choose the independent noise variance in each model so the same \(C_0=3/\gamma\) results; it is always positive. Then \(C_0,C_1,\dots,C_{n+1}\) match, but the effective covariance differs by \(4q_0^{n+1}/\sqrt{1-a_0^2}\). Both \(q_\gamma\) and \(q_0\) equal \(1-\sqrt{2\gamma}+O(\gamma)\) for small \(\gamma\). Thus the accelerated rate in order \(\sqrt\gamma\) has a second-order information obstruction in this broader model. It is **not** a lower bound for full marked trajectory observations with a Knudsen geometry prior.

Run `python3 verify.py | cmp - REPLAY.txt` for exact two-state and weighted-graph examples. The spectral bracket itself is the analytic statement proved above.
