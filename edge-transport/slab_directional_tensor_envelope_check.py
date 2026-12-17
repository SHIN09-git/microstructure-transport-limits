from fractions import Fraction as F
e=F(1,10)
ell=[F(1,4),F(1,4),F(1,2)]; fr=[F(8,15),F(2,5),F(8,15)]
a=[e+(1-e)*f for f in fr]
r=[f+(1-f)/e for f in fr]
A=sum(x*y for x,y in zip(ell,a))
H=1/sum(x*y for x,y in zip(ell,r))
U=1/sum(x/y for x,y in zip(ell,a))
V=sum(x/y for x,y in zip(ell,r))
assert A==F(11,20) and H==F(2,11) and U==F(667,1225) and V==F(305,1664)
for axis2 in (F(0),F(1,2),F(1)):
    print("x component squared",axis2,"exact endpoints",H*axis2+V*(1-axis2),U*axis2+A*(1-axis2))
assert U>H and A>V>H
gap=(U-H)*(e/H)**2
assert gap>F(".1")
print("at axial upper bound, sum of transverse deficits forced >=",gap,float(gap))
# Nonaffine exact quantities in the feature-concentrated example.
eta=F(1,10**6); f1=F(1,10**7); w=F(".005"); total=F(".995")
f2=(total-w*f1)/(1-w)
aa=[eta+(1-eta)*u for u in (f1,f2)]
rr=[u+(1-u)/eta for u in (f1,f2)]
A=w*aa[0]+(1-w)*aa[1]; V=w/rr[0]+(1-w)/rr[1]
assert 1<A/V<F("1.001")
print("concentrated example transverse width",float(A/V))
