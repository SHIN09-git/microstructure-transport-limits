from fractions import Fraction as F
from itertools import product

def base(L):
    assert L >= 16 and L % 4 == 0
    a = 2 if L % 3 else 3
    b, rem = divmod(L*L+a, 3)
    assert not rem
    A = {(1,1+j) for j in range(a)}
    B = {(1+i//(L//2),5+i%(L//2)) for i in range(b)}
    assert len(A)==a and len(B)==b and not A&B
    assert max(y for y,z in B)<L-1 and max(z for y,z in B)<L-1
    t=3*L//4
    assert t*(L*L-b)+(L-t)*a == L**3//2
    return a,b,t,A,B

def rank2_check(L):
    a,b,t,A,B=base(L)
    H={(x,y,z) for x,y,z in product(range(L),repeat=3)
       if ((y,z) not in B if x<t else (y,z) in A)}
    C=set(product(range(L),repeat=3))-H
    outcomes=[H,C]
    def tally(S,h):
        return sum(((x+h[0])%L,(y+h[1])%L,(z+h[2])%L) in S for x,y,z in S)
    for h in product(range(L),repeat=3):
        assert tally(H,h)==tally(C,h)
    for S in outcomes:
        reached={next(iter(S))}; todo=list(reached)
        for p in todo:
            for i,d in product(range(3),(-1,1)):
                q=tuple((p[j]+(d if i==j else 0))%L for j in range(3))
                if q in S and q not in reached:
                    todo.append(q);reached.add(q)
        assert len(reached)==len(S)
    print(f'L={L}: all {L**3} oriented two-point equalities; both phase graphs connected')

if __name__=='__main__':
    rank2_check(16)
    for L in (128,256,1024):
        a,b,t,_,_=base(L)
        eta=F(1,10**6)
        ub=4*(eta+(1-eta)*F(a,L*L))
        lb=F(b,L*L)
        print(f'L={L}: a={a}, b={b}, sigma_H<={ub}, sigma_K>={lb}, ratio>={lb/ub} ({float(lb/ub):.9f})')
