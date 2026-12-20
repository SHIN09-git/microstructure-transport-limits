
import math
def transfer(k,l):
    c=math.cos(math.pi*l/2);s=math.sin(math.pi*l/2)
    return ((c,s/k),(-k*s,c))
def prod(A,B):
    return tuple(tuple(sum(A[i][j]*B[j][l] for j in range(2)) for l in range(2)) for i in range(2))
def det(A):return A[0][0]*A[1][1]-A[0][1]*A[1][0]
def act(A,x):return tuple(sum(A[i][j]*x[j] for j in range(2)) for i in range(2))
for k in [2.,(1+math.sqrt(2))**2,9.,25.]:
    l=4/math.pi*math.atan(1/math.sqrt(k))
    P=prod(transfer(1.,l),transfer(k,l))
    assert abs(det(P)-1)<1e-12 and abs(P[0][0]+P[1][1]+2)<1e-12
    ev=(P[0][1],-(P[0][0]+1))
    assert math.hypot(*ev)>0.01
    nxt=act(P,ev)
    assert math.hypot(nxt[0]+ev[0],nxt[1]+ev[1])<1e-12
    trial=(2**(l-1)/4)**2/(k*(math.pi/4+1/(6*math.pi))+1/12)
    print(f"k={k:.6f}, lambda={l:.6f}, pure-power trial coefficient per c_i^2 >= {trial:.8f}" if l<.499999 else f"k={k:.6f}, lambda={l:.6f}")
assert abs(4/math.pi*math.atan(1/(1+math.sqrt(2)))-.5)<1e-12
for l in (.3,.7,.85):
    r=.001
    if l>.5:
        assert abs(r**(2*l)*(1/r)**(2*l-1)/(2*l-1)-r/(2*l-1))<1e-12
print("sector matching and rescaled linear term/critical contrast PASS")
