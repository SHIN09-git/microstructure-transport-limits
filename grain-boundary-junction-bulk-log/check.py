from fractions import Fraction as F
# Normalized theta interval length one, Δ=1.
# Energy of the piecewise-linear interpolation sum (voltage jump)^2/angle.
for sizes in [(1,1,1),(1,7,2),(5,3,11,17)]:
    widths=[F(x,sum(sizes)) for x in sizes]
    jumps=widths[:]
    assert sum(jumps)==1
    assert sum(j*j/w for j,w in zip(jumps,widths))==1
    disturbed=jumps[:]
    disturbed[0]+=F(1,29);disturbed[1]-=F(1,29)
    assert sum(j*j/w for j,w in zip(disturbed,widths))>1
    print(sizes,"exact linear minimum=1")
D=[F(1),F(3),F(5)]
D=[d-sum(D)/3 for d in D]
assert sum((D[i]-D[(i+1)%3])**2 for i in range(3))==3*sum(d*d for d in D)
for k,g in [(F(1),F(2)),(F(3,2),F(7,5))]:
    d=k/(k+g)
    assert k*(1-d)**2+g*d*d==k*g/(k+g)
    print("series",k,g,k*g/(k+g))
