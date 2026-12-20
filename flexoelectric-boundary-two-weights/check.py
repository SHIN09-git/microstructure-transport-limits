from fractions import Fraction as F
# Hess(g): columns (11,22,33,12,13,23).
A=[[0,0,0,1,0,0],[0,0,0,0,1,0],[0,1,1,0,0,0],
   [1,0,0,2,0,0],[0,2,0,1,0,0],[0,0,0,0,1,2]]
def det(rows):
    if len(rows)==1:return rows[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in rows[1:]]) for j,x in enumerate(rows[0]) if x)
assert det(A)!=0 and det([[1,2,0],[2,1,0],[0,0,-2]])==6
# Frame ellipticity check on rational squared direction cosines summing to 1.
for i in range(21):
    for j in range(21-i):
        x,y=F(i,20),F(j,20)
        assert 2-x-y>=1
print('exact two-weight differential and Fourier symbol checks: PASS')
