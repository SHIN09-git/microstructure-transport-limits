# A non-coordinate gauge survives calibrated feedback at one chemical boundary

Author-checked research note; not peer reviewed. The [controlled left-boundary shunt](../miec-electrical-chemical-feedback-inversion/README.md) can recover a chemical boundary Green function and the cross transfer, but those exact data still do not determine the raw heterogeneous material fields and contact pairs. This is an explicit transformation inside the positive one-dimensional two-rail model.

Let the chemical form be

    a_s(v,w)=∫[A v′w′+s c vw] dx + d_L v(0)w(0)+d_R v(L)w(L),
    d_j=1/Q_j,

and let the electrical forcing be F(w)=∫t′w −(a_L−t(0))w(0)+(a_R−t(L))w(L) for a smooth fraction t. The baseline electrical part is B=∫t(1−t)/A + Σ Q_j a_j(1−a_j). All conductivities, storage and contact resistances are positive.

### Affine-harmonic amplitude transformation

Take h(x)=1+β∫₀ˣ A(y)^{-1}dy with sufficiently small real β. Then h>0, h(0)=1, and Ah′=β. Substitute v=h u in both arguments of the chemical form. Integration by parts of the cross term, using (Ah′)′=0, gives the new coefficients

    Ã=A h², c̃=c h²,
    d̃_L=d_L h(0)²−β h(0),  d̃_R=d_R h(L)²+β h(L).

They remain positive. Define the transformed carrier split by t̃′=h t′ and end mismatches by ã_j−t̃(x_j)=h(x_j)(a_j−t(x_j)). This ensures F̃(u)=F(h u) and leaves one free additive constant in t̃ and ã_j. Reconstruct physical rail conductivities and contact pairs via S̃=Ã/[t̃(1−t̃)] and Q̃_j=1/d̃_j as usual.

The complete chemical excess electrical transfer stays fixed because the transformation is an invertible congruence (also with complex frequencies in the resolvent domain). A calibrated left endpoint coordinate u(0) equals v(0). Thus the left cross transfer, self Green function, and electrical responses for *every* left chemical shunt strength are unchanged once the ohmic baseline is matched.

Let K=∫ A^{-1}dx+ΣQ_j and m be the weighted mean fraction on the bulk and contacts. By the [exact dispersion variance identity](../heterogeneous-miec-chemical-dispersion-variance/README.md), B=K m(1−m)−Y(0), where Y(0) is the electrical chemical excess at DC. Since Y(0) is invariant, matching B reduces to K̃ m̃(1−m̃)=K m(1−m). If m≠1/2, sufficiently small β admits a unique nearby choice of m̃ by the nonzero derivative. Adjust the free additive constant to this value. This keeps all fractions positive and bounded away from one if true initially. Thus the *full* electrical transfer and all left feedback data can agree exactly even though the raw coefficients differ.

### Non-coordinate example and second-end test

Take L=1, A=c=1, d_L=d_R=1, t(x)=1/4+(x−1/2)/100, and matched end splits. Then K=3 and m=1/4. Choose β=1/4, h(x)=1+x/4. The transformed d are 3/4 and 15/8 and K̃=∫(1+x/4)^{-2}+4/3+8/15=8/3. Choosing m̃=(1−√(5/32))/2 gives K̃ m̃(1−m̃)=9/16 =K m(1−m). The transformed fraction t̃ is obtained by integrating h/100 and placing its weighted mean at m̃; its oscillation is only 9/800, so positivity is immediate. There is genuine chemical dispersion because t′ is not zero. The original product Ac is constant, whereas the transformed Ãc̃=h⁴ is not. A spatial coordinate change alone replaces A,c by reciprocal Jacobian factors, preserving the constant product property. Thus this is not merely a relabeling of the coordinate.

At the right end the calibrated potential changes by a factor 1/h(L) in the new specimen, and its self Green function by 1/h(L)². A labeled right chemical observation or right calibrated feedback can therefore break this particular gauge when its signal is nonzero. This is not a general two-ended uniqueness theorem. A model with fixed known chemical storage, independently known partial contacts, or fixed interior fields may not admit the transformation.

Replay: python3 check.py | cmp - replay.txt.
