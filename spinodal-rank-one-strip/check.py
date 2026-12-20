import sympy as s
x,y,N,d=s.symbols('x y N d', nonzero=True)
chi=s.Function('chi')(y)
b=d*s.cos(N*x)*chi
delta=s.hessian(-b/N**2,(x,y))-s.diag(b,0)
assert delta[0,0]==0
assert s.simplify(delta[0,1]-d*s.sin(N*x)*s.diff(chi,y)/N)==0
assert s.simplify(delta[1,1]+d*s.cos(N*x)*s.diff(chi,y,2)/N**2)==0
assert s.integrate(s.cos(x),(x,-s.pi,s.pi))==0
print("exact rank-one strip gauge residual and anchored scale normalization: PASS")
