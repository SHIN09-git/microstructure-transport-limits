from fractions import Fraction
# Exponent pairs represent h^a N^b. Substitute N=φ/h².
def transform(x):
    a,b=x
    return a-2*b,b
def mode(s):
    # Conductance h^4/N times square of integer winding singular value N^s.
    return transform((4,2*s-1))
iso = [mode(0)]*3
pisot = [mode(1),mode(Fraction(-1,2)),mode(Fraction(-1,2))]
coplanar = [mode(1),mode(1),mode(-2)]
assert iso == [(6,-1)]*3
assert pisot == [(2,1),(8,-2),(8,-2)]
assert coplanar == [(2,1),(2,1),(14,-5)]
assert all(tuple(map(sum,zip(*v)))==(18,-3) for v in (iso,pisot,coplanar))
assert all(a+2*b==4 for v in (iso,pisot,coplanar) for a,b in v)
for N in range(1,100000):
    # [N,0,1] [1,N,0] [0,1,0] are the rows of the column matrix.
    assert N*(N*0-0*1)+1*(1*1-N*0)==1
print('isotropic (rho exponent, phi exponent):', [(int(a),int(b)) for a,b in iso])
print('Pisot:', [(int(a),int(b)) for a,b in pisot])
print('coplanar:', [(int(a),int(b)) for a,b in coplanar])
print('determinant exponent pair (18,-3); all merge at rho^4 when phi~rho^2')
print('PASS analytic geometry is separate')
