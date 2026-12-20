# A binary geometry pair invisible through fifth order, but visible at seventh

Author self-check, ideal periodic thermal network. This is an application of established discrete multi-point reconstruction ambiguity from [Keleti–Kolountzakis, Theorem 2.23](https://arxiv.org/abs/math/0603415), not a claim of having discovered their combinatorial sets. The electrothermal recurrence was introduced in the [third-to-fifth harmonic example](../electrothermal-third-fifth-homometry/README.md). Here the physical model has **two** resistance levels, and the equivalence through fifth order is stronger than agreement of any finite set of frequency scans.

Use the same series drive and translation-invariant thermal ring. Let N=36, baseline r=1+χ and take one of the following high-resistance subsets modulo 36:
    S={0,1,3,4,12,15,19,22,24,27},
    T={0,3,4,7,12,15,22,24,25,27}.
These instantiate the cited construction with p=2,q=3,r=2,d=3. Their 1-, 2- and 3-point circular counts agree for every ordered offset (repeated offsets allowed); their four-point counts do not. No rotation or reflection identifies the two. The script verifies every finite three-point count exactly, and does not rely on frequency fitting.

## Through which electrical order is geometry invisible?

The voltage coefficient of order 2j+1 under a small spatially uniform electrical drive is a translation-invariant homogeneous polynomial of degree j+1 in the reference resistance vector. For simple linear temperature coefficient this follows by repeated Duhamel heat evolutions and pointwise multiplication by r; for a common analytic relative resistance factor g(θ), the same degree count follows inductively because current squared supplies two amplitude powers and the nonlinear source is r times products of lower temperature coefficients. The underlying calibrated thermal operator must remain the same and translation-invariant. At any finite time, for an arbitrary bounded weak-drive waveform initiated from zero temperature deviation, coefficients can therefore be written as sums of products of j+1 entries of r with translation-invariant kernels. Equivalently, average the polynomial over all cyclic shifts and group offsets: the only r dependence is through the (j+1)-point circular correlation. Since r=b+dχ retains equality of those correlations if all indicator counts through j+1 agree, the complete measured weak waveform responses through electrical order five are identical. In particular all single-sine linear, third and fifth harmonic curves agree. This is not a finite-amplitude indistinguishability theorem.

## Seventh-order exact departure for linear relative temperature factor

Take h=κ=C=α=1 in the normalization of the earlier note and relative resistance factor 1+αθ. For complex single-frequency excitation the normalized seventh coefficient is

    V7(s)=α³ r^T G6 diag(r) G4 diag(r) G2 r,
    G_(2j)=(I+Δ_N+2j s I)^(-1).

At s=0 the mixed difference V7^S−V7^T is exactly 46678/8398323, and at positive real s=1 it is 275394904154/64508965084256121. This establishes that the seventh curves differ and that physically complex frequencies near zero also distinguish. It does not imply nonzero at every complex frequency, or separate out unrelated electrical/thermal nonlinearities. The drive amplitude appears to the seventh power, which is a separate practical challenge. The two exact values come from rational periodic Green functions evaluated directly, not inferred merely from mismatched fourth correlations.

This gives binary examples of deeper exact blindness than the pair matched only through third order. The [smooth two-tone family](../electrothermal-arbitrary-harmonic-blindness/README.md) gives arbitrary finite depth in a different, nonbinary class. Nothing here asserts a corresponding arbitrary depth for binary rings.

Run `python3 check.py | cmp - replay.txt` for exact finite word counts, non-equivalence under reversal and exact sixth-thermal/seventh-electrical coefficient evaluation.
