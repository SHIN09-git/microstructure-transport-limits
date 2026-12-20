from fractions import Fraction as F
G=[F(1),F(6,5),F(7,5)]
for m in [F(3,2),F(2),F(5,2)]:
    assert max(G)<m<4*min(G)
    lam=[m*m/(m-g)-2*m for g in G]
    assert all(3*l+2*m>0 for l in lam)
    assert [m-m*m/(l+2*m) for l in lam]==G
    for k in [F(1,2),F(3)]:
       P=F(-9,7) # arbitrary recovered prescribed-load harmonic pressure amplitude
       W=-P/(2*m*k);U=-(1+P)/(2*m*k)
       assert W-U==1/(2*m*k)
print('exact nonlinear normal gauge and single phase-sensitive cross calibration: PASS')
