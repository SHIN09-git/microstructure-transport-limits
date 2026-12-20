import sympy as s
u,v,w=s.symbols("u v w")
S=s.Matrix([[u,v],[v,w]])
A=s.Matrix([[2,1],[1,2]])
B=s.diag(3,-1)
mat=(S*A-A.T*S)[0,1],(S*B-B.T*S)[0,1]
assert s.solve(mat,(u,v))=={u:w,v:0}
x,y=s.symbols("x y")
scale=s.exp(x)
H=s.hessian(s.exp(x),(x,y))
assert H==scale*s.diag(1,0)
assert (scale*A)/scale==A and H/scale==s.diag(1,0)
Arot=s.Matrix([[0,-1],[1,0]])*A*s.Matrix([[0,1],[-1,0]])
Brot=s.diag(-1,3)
k=s.symbols('k')
assert (-k**2*B-k**4*A).charpoly().as_expr()==(-k**2*Brot-k**4*Arot).charpoly().as_expr()
print("exact noncommuting symmetrizer, rank-one ambiguity and eigenvalue-only alias: PASS")
