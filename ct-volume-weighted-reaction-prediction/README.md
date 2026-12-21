# Positive prediction of mean reaction lifetime from weighted phase words

Research draft, author-side checked. In a periodic medium with uniform molecular diffusivity and finite volumetric reaction inside one binary phase, a small list of Green-weighted phase averages suffices to predict mean survival to a controlled order. A one-point volume-only guarantee is sharp in a weak-reaction regime, and a Chebyshev forecast remains possible when the corresponding power series is not useful. This is a soft-trap problem, not an absorbing or Robin moving wall, a fitted pore model, or an instrument prescription.

## 1. The sharp volume-only scale

On the unit three-torus let V=1_E be any measurable binary phase, f=|E|>0, H=−D_0 Delta+kappa V, and let tau=<1,H^-1 1> be mean survival. For any kappa,D_0>0 and any shape,
\[
 \lambda_{\min}(H)\gtrsim \left[(\kappa f)^{-1}+(D_0 f^{1/3})^{-1}\right]^{-1},
 \qquad
 \tau\lesssim (\kappa f)^{-1}+(D_0 f^{1/3})^{-1} .
\]
To see this, write a test function u=m+v with v mean zero. Then f|m|²≤2 integral_E |u|²+2 f^{2/3}||v||_6². Use periodic Poincaré and Sobolev inequalities and add ||v||² to bound ||u||² by the form. Conversely for volume sufficiently small, take E to be a single ball of radius comparable to f^{1/3}. The constant trial gives lambda<=kappa f and tau>=1/(kappa f). A smooth test vanishing on the ball and equal to one outside twice its radius has energy O(D_0 f^{1/3}), integral bounded below and mass bounded below. Rayleigh and <1,H^-1 1>>=(integral u)^2/<u,Hu> give the other inequalities. Thus both volume-rate regimes are genuinely present at fixed f; no arbitrary sharp constants are claimed.

## 2. A weighted Stieltjes law and the weak-reaction hierarchy

Let G be the inverse of −D_0 Delta on the mean-zero subspace, extended by zero on constants. Its free Green kernel is translation invariant and integrable; its only singularity is the usual 1/r. Put p=G^{1/2}V and B=G^{1/2}VG^{1/2}. Resolving the constant block of the positive operator H gives the exact identity
\[
 F=\tau^{-1}=\kappa f-\kappa^2 \langle p,(I+\kappa B)^{-1}p\rangle .
\]
The inverse in the complementary block is coercive even as kappa tends to zero on the mean-zero subspace. This identity concerns the inverse of the *mean*, not the principal decay rate. The positive B has norm at most beta=C f^{2/3}/D_0 and ||p||²<=f beta. One can obtain both directly from Schur bounds on 1_E G 1_E: the absolute free kernel is bounded by C/D_0 times (1+1/r), and integrating it over a set of volume f is at most C f^{2/3}/D_0 by splitting at r=f^{1/3}. Nonzero spectra of the two factorizations agree. Let rho=kappa beta.

Expanding the positive resolvent gives alternating enclosures after every order (the sign of the residual follows from commutation with positive B), and a truncation through kappa^L for L>=1 has error bounded by kappa f rho^L. The first observation f is therefore already a relative O(rho) predictor of the inverse mean for small rho. The coefficients beyond f are
\[
 b_j=\langle p,B^jp\rangle =
 \int V(x_0)G(x_0-x_1)V(x_1)\cdots
       G(x_j-x_{j+1})V(x_{j+1})\,dx_0\cdots dx_{j+1}.
\]
Thus they are weighted correlation words of lengths j+2, not a need to measure every offset of the full word table. For example the first correction is the Newton-weighted two-point function, not another independently fitted timescale. These cyclic-free chain kernels are absolutely integrable against bounded labels. In a binary point-read oracle, take a uniform starting position and each successive displacement independently with density proportional to |G|, then restore the kernel signs and known norms; the product of the j+2 labels gives an unbiased coefficient estimator. Fresh independent symmetric flips at known rate p_flip<1/2 can be handled with the usual decode (Y−p_flip)/(1−2p_flip) at each vertex; variance constants grow with word length and flip rate. This model has ideal positions and no persistent spatial error.

## 3. Exact weighted words still give a finite, nonperturbative predictor

For exact mean-free spectral moments of B supported on [0,beta], set
\[
 q_K(t)=\frac{1-T_{K+1}(2t/\beta-1)/T_{K+1}(-1-2/\rho)}{1+\kappa t}.
\]
This is a polynomial of degree K since the numerator vanishes at t=−1/kappa. The polynomial forecast <p,q_K(B)p> has **relative** error on the correction in F at most
\[
 e_K = |T_{K+1}(-1-2/\rho)|^{-1}
     =[\cosh((K+1)\operatorname{arcosh}(1+2/\rho))]^{-1}.
\]
It follows from the scalar interval bound and positivity of the spectral measure. Since kappa² times this correction lies in [0,kappa f], and the volume-only bound controls F below by lambda_min, the relative error on F is at most C(1+rho)e_K (absorbing universal constants in the definition of rho). At large rho it suffices to take K=O(sqrt(rho) log((1+rho)/epsilon_rel)) to make the relative error small. The maximum phase-word length is K+2. Convert F to tau only after its certified interval has a strictly positive lower end.

There is a convenient noise parameterization. Put r=(sqrt(1+rho)−1)/(sqrt(1+rho)+1). On [0,beta] the ordinary Chebyshev expansion of 1/(1+kappa t) has coefficients 1/sqrt(1+rho) and 2(−r)^j/sqrt(1+rho) for j>=1, in the basis T_j(2t/beta−1). Their absolute sum is exactly one. Consequently independently bounded additive errors delta in the **Chebyshev moments themselves** give at most delta correction error before multiplying by kappa²; the omitted uniform kernel tail is <=2 r^{K+1}. This is a stability claim for a specified finite set of spectral weighted averages. It does not say that estimating them from noisy raw phase tables is cheap: the signed transformation to that basis can have substantial variance at high order. The exact rational checker independently verifies these enclosure identities on a positive three-atom measure.

## 4. A shape-free random-trajectory alternative for exact labels

One can also estimate tau without tabulating any correlations. Start uniformly, take successive independent exponential waiting times of rate kappa and Gaussian Brownian displacements with covariance 2D_0 times the waiting time, modulo the torus. Stop at the first read in the high reaction phase, and return the elapsed time T. Conditional on the Brownian path this is Poisson thinning with integrated hazard kappa integral V, hence T is an exact sample of the lifetime. Optional stopping at bounded truncations, then monotone convergence, gives expected label count kappa tau. E[T²]=2<1,H^-2 1><=2 tau/lambda_min, so its variance can be bounded by the same certified volume scale. The estimator uses an ideal **noiseless** phase oracle; feeding in flipped labels changes the stopping law and is not justified. It quantifies what a direct stochastic simulation can do, not surface reaction equipment, scanning cost, or a cost lower bound.

## 5. Seventh order does not suffice for the next coefficient

On the [67%-solid seven-deck sphere pair](../ct-spherical-seven-deck-67pct/README.md) the two F expansions coincide through kappa^7 by the exact chain representation. The order-eight coefficient differs: in the Green coefficient with eight vertices, any contribution containing at most seven varied centers matches by fine-shift invariance of the common background. The sole full local eight-sphere cluster contributes a positive product of seven near-field Newton weights on A; no counterpart exists in B. Contributions visiting different macrocells lose a factor delta^-1, and repeated points cancel (geometry known from the parent and the [soft trap comparison](../ct-seven-deck-soft-trap-lifetime/README.md)). At sufficiently small delta then eps, this gives a nonzero negative A-minus-B order-eight coefficient of the inverse mean. Thus the complete seven-point laws cannot, in general, improve the next perturbative identification order. It is a statement about the first missing coefficient at fixed geometry and weak kappa, not a lower bound on the number of Monte Carlo trials.

Diffusion-reaction survival and spectral bounds have a substantial classical literature; compare [Torquato and Yeong](https://doi.org/10.1063/1.473941). The proposed increment here is the particular weighted observation guarantee with volume-scaled conditioning and the matched-geometry obstruction. It is not a claim that Stieltjes approximation or Poisson simulation are new.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
