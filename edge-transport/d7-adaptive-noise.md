# The adaptive registration advantage persists under independent bit errors

Research draft; depends on the [nominal noiseless merge-stripe registration construction](https://github.com/SHIN09-git/microstructure-transport-limits/blob/0458a9798e44336446f065bbc62a0bd35a823b7a/edge-transport/d7-adaptive-registration.md). Let \(g=1-2p>0\) be the gap of an
ideal symmetric bit-flip channel, with fresh independent error
at every report even for repeated reads of the same spatial location.
The two known nominal thick D7 templates have \(R=\sqrt r\),
unknown translation and known orientation. An adaptive procedure
with error probability at most \(\alpha\) for either template
and any translation uses
\[
O\left(\frac{\log(2/r)+\log(2/\alpha)}{\sqrt r\,g^2}\right)
\]
point reads if a positive lower bound on \(g\) is known
(substitute that bound in the cost if it is not the actual gap).
For \(p\in[1/4,1/2)\), any adaptive strategy with this uniform
error guarantee needs
\[
\Omega\left(\frac{\log(1/\alpha)}{\sqrt r\,g^2}\right)
\qquad (0<\alpha\le1/4),
\]
even if the two hypotheses only need those error probabilities
averaged separately over uniform unknown translations.
This is an ideal read channel on a known two-template family,
not a statement about real sensors, unknown orientation or
phase masks, correlated read errors, or arbitrary geometric edits.

## Upper bound by robust simulation

Run the deterministic noiseless procedure, which uses at most
\(m\le C/\sqrt r\) ideal label calls. For each such location
take an odd number \(L=O(g^{-2}\log(2m/\alpha))\) of fresh
reports and feed it their majority. Until the first majority
failure, the procedures follow the same branch; even conditional
on any valid earlier history, independent repeats at the chosen
point have error chance \(p\) and Hoeffding bounds their
majority failure by \(\alpha/m\). A union bound over the first
failure suffices. On the complementary event the exact
classification proof applies. This deliberately uses repeated
measurements and is not robust to spatially persistent noise.

## Adaptive KL lower bound with a common all-low reference

Let \(P_c\) be the transcript distribution under template \(c\)
with a uniform unknown translation and the same bit-flip channel.
Use a comparison experiment \(Q\) in which every underlying
label is low and the channel still independently flips with
probability \(p\). This reference is used only to prove a lower
bound, not assumed to be one of the two physical samples.
Augment all experiments by an independent seed and the uniform
translation, unrevealed to the query rule but included in the
KL calculation. Pad every rule to \(n\) observations if it
otherwise stops early, and preserve the original decision.
Under \(Q\), all reports and hence queried coordinates are
independent of the translation. The KL chain rule **in the
direction \(Q\) to \(P_c\)** averages each conditional
divergence using histories under \(Q\).
At a fixed \(Q\)-history and underlying translation the next
coordinate is the same query-function in both experiments.
If template \(c\) is low at it, their next-report laws are
identical. If high, their divergence is that of
\(\mathrm{Ber}(p)\) versus \(\mathrm{Ber}(1-p)\):
\[
g\log((1-p)/p)\le Cg^2\qquad(p\in[1/4,1/2)).
\]
Averaging over the still-uniform translation under \(Q\) makes
the probability of the “high” case precisely the volume
fraction \(f_c\). Thus \(D_{\rm KL}(Q\Vert P_c)\le C n f_c g^2\)
even in the augmented experiment. Removing translation or
histories gives the same upper bound for the actual decision.
The reverse KL direction would not justify that independence.

One of the two decision events \(E=\{\mathrm{output}=0\}\) or
\(\{\mathrm{output}=1\}\) has \(Q(E)\ge1/2\)
(ties or abstentions may first be resolved into binary decisions
without worsening errors). For the opposite physical template
\(P_c(E)\le\alpha\). If \(0<\alpha\le1/4\), binary relative
entropy is at least \(D_{\rm KL}(\mathrm{Ber}(1/2)\Vert
\mathrm{Ber}(\alpha))=\tfrac12\log[1/(4\alpha(1-\alpha))]\);
monotonicity holds in each argument on the indicated ranges.
This is bounded below by a universal positive multiple of
\(\log(1/\alpha)\) on that range (for \(\alpha\le1/16\) use
\(\tfrac12[\log(1/\alpha)-\log4]\); otherwise use the
positive bound at \(1/4\)). Since \(f_c\le C\sqrt r\)
for the thick geometry, combining both inequalities proves
the stated bound. For a fixed constant Bayes advantage rather
than both small errors separately, Pinsker and the TV triangle
through \(Q\) already yield \(\Omega(1/(\sqrt r\,g^2))\).
