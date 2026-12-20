from fractions import Fraction as Q
def sign(x):
    return (x>0)-(x<0)
def G(x):
    return x+Q(2,5)*x*x+Q(1,7)*x**3
def J(m,u):
    return G(m+u)-G(m-u)
for h in (Q(1,100),Q(1,17),Q(1,2)):
    for x in [-2,-h,-h/2,-h/3,Q(0),h/5,2]:
        assert (sign(x+h/2)*J(h/2,abs(x+h/2))
                -sign(x)*J(0,abs(x)))==G(x+h)-G(x)
print('exact signed two-center difference with both degenerate amplitudes: PASS')
