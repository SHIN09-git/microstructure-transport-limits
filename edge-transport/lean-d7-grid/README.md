# Exact tensor-grid count and line-mean margins

Companion to the D7 noisy registration study at material-research commit
8559931. On dyadic R=2^(-k), r=R² with 128 x sites and 16·2^k sites per
transverse side, the exact count is 32768/r (equality stated after
clearing denominators in Lean). The noiseless on-stripe fraction is one;
provided the off-stripe fraction is at most 1/4, independent fresh flips with
p≤1/2 shift the corresponding expectations to opposite sides of 1/2
with margins (1−2p)/4. The two inequalities are proved for arbitrary integer
numerators and, interpreted as fractions, positive denominators. They have a
strict useful gap only at p<1/2. No particular instrument, geometric bound on
stripes or labels, adaptive registration method, KL bound, or concentration
inequality is verified in this package. No native decision procedure is used.

With Lean 4.24.0 on PATH:

    sha256sum -c SHA256SUMS
    lake build
    lake env lean Grid.lean
