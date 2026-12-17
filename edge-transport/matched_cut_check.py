from itertools import product
import numpy as np

def make(L):
    assert L>=48 and L%48==0
    t,X,r=L//2,3*L//4,L//12
    a,b=L//8,3*L//8
    planar=[]
    for j in range(r):
        row=list(range(a,b+1))
        if j%2: row.reverse()
        y=a+3*j
        planar.extend((X,y,z) for z in row)
        if j!=r-1:
            planar.extend((X,y+k,row[-1]) for k in (1,2))
    s,f=planar[0][1:],planar[-1][1:]
    pipe=[(x,*s) for x in range(t,X)]+planar+[(x,*f) for x in range(X+1,L)]
    n=len(pipe)-t
    B=(3*L//4,3*L//4)
    U={(t+i//(L//4),t+i%(L//4)) for i in range(n)}
    assert 0<n<(L//4)**2 and len(U)==n and B not in U
    assert s not in U and f not in U and B!=s and B!=f
    assert len(pipe)==L*L//48+3*L//4-3 and len(set(pipe))==len(pipe)
    assert t*(L*L-1)-n+len(pipe)==L**3//2
    return pipe,U,B

adj=[q for q in product((-1,0,1),repeat=3) if 1<=sum(map(abs,q))<=2]
face=[q for q in adj if sum(map(abs,q))==1]
def conn(H):
    L=H.shape[0]
    p=tuple(map(int,np.argwhere(H)[0])); seen={p}; todo=[p]
    for p in todo:
        for d in face:
            q=tuple((x+y)%L for x,y in zip(p,d))
            if H[q] and q not in seen:
                seen.add(q);todo.append(q)
    return len(seen)

def check(L):
    pipe,U,B=make(L)
    order={p:i for i,p in enumerate(pipe,1)}
    M=len(pipe)
    tt=L//2
    def slab(p):
        x,*yz=p
        yz=tuple(yz);x%=L
        return x<tt and yz!=B and not (x==0 and yz in U)
    def rank(p):
        x,y,z=p
        if p in order:return order[p]
        if slab(p):return M+1 if x>=L else 0
        return None
    maxedge=0
    for i,p in enumerate(pipe,1):
        q=pipe[i] if i<M else (L,*p[1:])
        assert sum(abs(x-y) for x,y in zip(p,q))==1
        for d in adj:
            q=tuple(x+y for x,y in zip(p,d))
            j=rank(q)
            if j is None:continue
            if d in face:assert abs(i-j)==1,(p,q,i,j)
            maxedge=max(maxedge,abs(i-j))
    assert maxedge<=4
    assert sum(p[0]==tt and slab((tt-1,*p[1:])) for p in pipe)==1
    if L==48:
        H=np.zeros((L,L,L),dtype=bool);H[:tt]=1;H[:tt,B[0],B[1]]=0
        for y,z in U:H[0,y,z]=0
        for p in pipe:H[p]=1
        C=~H
        assert conn(H)==conn(C)==L**3//2
        assert np.count_nonzero(H[tt-1]&H[tt])==np.count_nonzero(C[1]&C[2])==1
        for h in [(1,0,0),(0,71,12),(4,5,6),(L-1,L-1,L-1),(17,24,47)]:
            assert np.count_nonzero(H&np.roll(H,h,(0,1,2)))==np.count_nonzero(C&np.roll(C,h,(0,1,2)))
        print("L=48: BFS both half-volume phases; exact cut interfaces and sampled correlation checks")
    print(f"L={L}: pipe {M}, notch {len(U)}, largest high contact arc jump {maxedge}")

if __name__=='__main__':
    for L in (48,96,144,240,1008):
        check(L)
