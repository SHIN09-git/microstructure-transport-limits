from fractions import Fraction as F
A=[('0','0'),('.001','20'),('.0151','20'),('.0181','.6200'),('1.5088','.1568'),('3.0176','0')]
B=[('0','0'),('.0023','45'),('.0477','45'),('.0572','.6975'),('.2529','.1764'),('.5057','0')]
A=[(F(x),F(y)) for x,y in A]; B=[(F(x),F(y)) for x,y in B]
def piece(T,x):
    for (a,p),(b,q) in zip(T,T[1:]):
        if a<=x<=b:return p+(x-a)*(q-p)/(b-a)
    raise AssertionError(x)
def ranks(T):
    terminal=T[-1][0]; peak=max(q for _,q in T)
    return piece(T,terminal/20)/peak
a,b=ranks(A),ranks(B)
assert a<F(".030") and b==1 and (b-a)/2>F(".485")
f0,f1=F(9,200),F(11,200)
assert A[3][0]<f0*A[-1][0]<f1*A[-1][0]<A[4][0]
assert B[1][0]<f0*B[-1][0]<f1*B[-1][0]<B[2][0]
assert A[3][1]/max(v for _,v in A)==F(".031") and A[4][1]<A[3][1]
def area(T): return sum((b-a)*(q+p)/2 for (a,p),(b,q) in zip(T,T[1:]))
W0,W90=area(A),area(B); R=A[-1][0]
assert W0==F("1.0202078") and W90==F("2.4196212")
assert 2*(W90-W0)/(F(22,7)*R)>F(".295")
print("normalized axial fits force mismatch > 0.485 (nominal terminals)")
print("even plus/minus 10 percent terminal flexibility forces mismatch > 0.4845")
print("rounded table work 1.0202078 versus 2.4196212 N/mm")
print("a memoryless potential matching both would need peak transverse arc traction > 0.295 MPa")
print("PASS")
