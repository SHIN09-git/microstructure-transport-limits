from fractions import Fraction as F
for r in (F(1,4),F(1,16),F(1,256)):
    top=(1+r)/(1-r)
    bot=(1-r)/(1+r)
    # Normalized diagonal difference coth(s)-tanh(s), r=exp(-2s).
    assert top-bot==4*r/(1-r*r)
    csch2=4*r/(1-r)**2
    assert top*top-csch2==1
    # Schur elimination of the seam in a free-ended arm.
    assert top-csch2/top==bot
    print(r,bot,top,top-bot)
print("exact arm brackets and zero-load elimination verified")
