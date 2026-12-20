from itertools import combinations
for beta in [[1,3,9],[1,3,9,27],[1,3,9,27,81]]:
    n=len(beta)
    B=sum(beta)
    S={sum(t) for k in range(n+1) for t in combinations(beta,k)}
    assert len(S)==2**n
    P=S-{0,B}
    assert all(b not in {x+y for x in P for y in P} for b in beta)
    C={0}
    for a in range(n):
        for L in range(1,n):
            C.add(sum(beta[(a+j)%n] for j in range(L)))
    J=1+n*(n-1)
    assert len(C)==J
    # Derivative blocks and two-model DC cross-product bound.
    assert len(C|{B+v for v in C})==2*J
    assert (n-1)+(n-1)+1==2*n-1
    print(n,"DC",4*J,"AC biases",4*n*n,"positive frequencies",n)
print("finite nonresonance and frequency denominator checks verified")
