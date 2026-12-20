from fractions import Fraction as F
for W in map(F,[1,2,9]):
    for h in map(F,[1,3,8]):
        for s in [F(0),F(1,7),F(1,2),F(17,18),F(1)]:
            for X,Y in [(F(1), F(0)), (F(0),F(1)),(F(7,4),F(-3,8))]:
                gap=s*W*X + h*Y
                en=W*X**2
                en+=( (1-s)*gap**2+s*(gap-W*X)**2
                     +(1-s)*(2*h*Y-gap)**2+s*(2*h*Y+W*X-gap)**2 )/(2*h)
                assert en==(W+W**2/h*s*(1-s))*X**2+h*Y**2
print("two-row graph coefficients, windings, and vanishing cross term: exact")
ax, ay=F(4,5),F(2,5)
assert ax+ax/4==1
x_sq=ax**2*(1+F(1,2)+F(1,12)); y_sq=ay**2/3
assert x_sq==F(76,75) and y_sq==F(4,75) and x_sq+y_sq==F(16,15)
assert ax**2+ay**2==F(4,5)
assert 11/(x_sq+y_sq+10*F(4,5))==F(165,136)
print("staggered cube divergence-free trial bulk=16/15 and face=4/5")
print("finite r sigma=10: aligned/staggered resistivity >= 165/136")
