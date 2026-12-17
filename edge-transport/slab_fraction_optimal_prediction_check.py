from fractions import Fraction as F

def endpoints(eta, lengths, fracs):
    assert sum(lengths)==1
    high=sum(x*y for x,y in zip(lengths,fracs))
    return 1/(high+(1-high)/eta),1/sum(x/(eta+(1-eta)*y) for x,y in zip(lengths,fracs))

def clamp(x,lo,hi):
    return max(lo,min(x,hi))

def threshold(lengths, lows, highs, target):
    assert sum(x*y for x,y in zip(lengths,lows))<=target<=sum(x*y for x,y in zip(lengths,highs))
    knots=sorted(set(lows+highs))
    for a,b in zip(knots, knots[1:]):
        A=sum(w*clamp(a,l,h) for w,l,h in zip(lengths,lows,highs))
        B=sum(w*clamp(b,l,h) for w,l,h in zip(lengths,lows,highs))
        if A<=target<=B:
            t=a if A==B else a+(b-a)*(target-A)/(B-A)
            return [clamp(t,l,h) for l,h in zip(lows,highs)]
    assert len(knots)==1
    return knots*len(lengths)

eta=F(1,10**6)
ell=[F(".005"),F(".995")]
f=F(".995")
for eps in (F(1,10**7),F(1,10**6),F(1)):
    fs=threshold(ell,[F(0),F(0)],[eps,F(1)],f)
    L,U=endpoints(eta,ell,fs)
    assert sum(u*w for u,w in zip(fs,ell))==f
    print("eps",eps,"L",float(L),"U",float(U),"ratio",float(U/L))
    if eps==F(1,10**7): assert F("1.099")<U/L<F("1.1")
    if eps==F(1,10**6): assert F("1.999")<U/L<F(2)
    if eps==1: assert U==F(".995000005") and U/L>4900

ell=[F(1,4),F(1,4),F(1,2)]
fs=threshold(ell,[F(".5"),F("0"),F(".2")],[F(".8"),F(".4"),F(".7")], F(".5"))
assert fs==[F(8,15),F(2,5),F(8,15)]
L,U=endpoints(F(1,10),ell,fs)
print("three slab clipped vector",*fs,"endpoints",L,U)
def collar(N):
    eta=F(1,10)
    return 1/(1/U+len(ell)*(eta**-2+4/eta)/N)
assert collar(10**6)>F(".999")*U
print("three slab approached upper",float(collar(10**6)),float(U))
