#!/usr/bin/env python3
"""Symbolic modal strip and exact rounded prism graph checks."""
from itertools import combinations
import sympy as s
from multiterminal import network, graph_minimum, AXES, RT, F as f

if not __debug__: raise SystemExit("Use assertions.")

def modal():
    a,p,T,b=s.symbols('a p T b',positive=True)
    t=s.symbols('t',real=True)
    mu=a*p
    g=(s.cosh(p*(T-t))+(b/mu)*s.sinh(p*(T-t)))/(s.cosh(p*T)+(b/mu)*s.sinh(p*T))
    assert g.subs(t,0)==1
    assert s.simplify(s.diff(g,t,2)-p**2*g)==0
    assert s.simplify((a*s.diff(g,t)+b*g).subs(t,T))==0
    al=mu*(b+mu*s.tanh(p*T))/(mu+b*s.tanh(p*T))
    assert s.simplify((-a*s.diff(g,t).subs(t,0)-al).rewrite(s.sinh))==0
    assert s.simplify(al.subs(T,0)-b)==0
    assert s.limit(al,T,s.oo)==mu
    print("finite Robin equation, stationarity, impedance and endpoint limits: PASS")

def four():
    u,v=s.symbols('u v',positive=True)
    row=s.Matrix([[u/2+v/4,-v/4,v/4-u/2,-v/4]])
    Q=s.Matrix(4,4,lambda i,j:row[(j-i)%4])
    V=s.Matrix([[1,1,1,0],[1,-1,0,1],[1,1,-1,0],[1,-1,0,-1]])
    assert Q*V==V*s.diag(0,v,u,u)
    x=s.symbols('x',positive=True)
    rr=2*u/v-1
    rg=rr.subs({u:RT*s.tanh(RT*x),v:2*s.tanh(2*x)})
    rb=rr.subs({u:RT*s.coth(RT*x),v:2*s.coth(2*x)})
    assert s.series(rg,x,0,4).removeO()==2*x**2/3
    assert s.series(rb,x,0,4).removeO()==1-4*x**2/3
    assert s.limit(rg,x,s.oo)==RT-1 and s.limit(rb,x,s.oo)==RT-1
    print("4 terminals opposite/adjacent: gap",s.series(rg,x,0,4),
          "; bridge",s.series(rb,x,0,4),"; sharp",RT-1)
    M=s.diag(1,2,3)
    one=s.ones(3,1)
    P=M-M*one*one.T*M/sum(M.diagonal())
    assert P*one==s.zeros(3,1)
    assert P.rank()==2 and all(-P[i,j]==M[i,i]*M[j,j]/6
                               for i,j in combinations(range(3),2))
    print("unequal terminal widths bridge weights",[-P[i,j] for i,j in combinations(range(3),2)])

def prism():
    N,E,_=network()
    def one(a,b):
        links=[(i,j,t,a if w==f(1,2) else b if w==(RT-1)/2 else w)
               for i,j,t,w in E]
        A=[graph_minimum(N,links,e) for e in AXES]
        for i,j in combinations(range(3),2):
            v=tuple(x+y for x,y in zip(AXES[i],AXES[j]))
            assert s.simplify(graph_minimum(N,links,v)-A[i]-A[j])==0
        assert A[0]==A[1] and A[2]==2+RT
        return A[0]
    gap=one(1,0);bridge=one(f(1,4),f(1,4));truncated=one(f(1,4),0)
    assert s.simplify(gap-(20+9*RT)/17)==0
    assert s.simplify(bridge-(-f(1,4)+9*RT/8))==0
    assert s.simplify(truncated-(-f(133,68)+36*RT/17))==0
    assert s.simplify((bridge-truncated)/bridge)>f(22,100)
    print("prism horizontal gap (unit pair weight)",gap)
    print("prism horizontal bridge (unit pair weight)",bridge)
    print("same bridge, opposite 4-terminal couplings omitted",truncated)
    print("vertical (both)",2+RT)
    print("relative bridge underestimate",s.N((bridge-truncated)/bridge,10))

if __name__=='__main__':
    modal();four();prism()
    print("PASS: symbolic contact formula and exact finite graph controls.")
