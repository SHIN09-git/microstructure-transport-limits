#!/usr/bin/env python3
"""Exact rank-three carrier certificate: only Python's standard library."""
from collections import defaultdict, deque
from itertools import combinations_with_replacement, permutations, product

if not __debug__:
    raise SystemExit("Do not use Python -O: the certificate uses assertions.")

CAP4 = 10 # quadrupled length; we classify all carriers shorter than 5/2
VEC = [v for v in product(range(-2, 3), repeat=3)
       if any(v) and sum(map(abs, v)) <= 4]
FIRST = [v for v in VEC if v == tuple(sorted(map(abs, v), reverse=True))]

def dot(a, b):
    return sum(x*y for x, y in zip(a, b))

def twice_g(w):
    return max(2*max(map(abs,w)), sum(map(abs,w)))

def independent(a,b,c):
    return ((a[1]*b[2]-a[2]*b[1])*c[0] +
            (a[2]*b[0]-a[0]*b[2])*c[1] +
            (a[0]*b[1]-a[1]*b[0])*c[2]) != 0

def topo():
    """Connected labeled multigraphs, loops allowed, canonicalize labels."""
    for n in range(1,5):
        pairs = list(combinations_with_replacement(range(n),2))
        seen = set()
        for edges in combinations_with_replacement(pairs,n+2):
            deg = [0]*n
            neighbors = [set() for _ in range(n)]
            for a,b in edges:
                deg[a] += 1
                deg[b] += 1
                neighbors[a].add(b)
                neighbors[b].add(a)
            if min(deg) < 3:
                continue
            reach = {0}
            for _ in range(n-1):
                reach |= {y for x in reach for y in neighbors[x]}
            if len(reach) != n:
                continue
            name = min(tuple(sorted(tuple(sorted((p[a],p[b]))) for a,b in edges))
                       for p in permutations(range(n)))
            if name not in seen:
                seen.add(name)
                yield n,name

def cycle_data(n,edges):
    """Oriented fundamental cycles via BFS tree and all simple cycles."""
    adjacent = [[] for _ in range(n)]
    tree, found, queue = set(), {0}, deque([0])
    while queue:
        i = queue.popleft()
        for j,(a,b) in enumerate(edges):
            if a == i and b not in found:  v,sg=b,1
            elif b == i and a not in found: v,sg=a,-1
            else: continue
            found.add(v)
            queue.append(v)
            tree.add(j)
            adjacent[i].append((v,j,sg))
            adjacent[v].append((i,j,-sg))
    chords = [j for j in range(len(edges)) if j not in tree]
    assert len(chords) == 3
    basis = []
    for edge in chords:
        c = [0]*len(edges)
        c[edge] = 1
        a,b = edges[edge]
        parent, queue = {b:None}, deque([b])
        while queue:
            i = queue.popleft()
            for k,j,sg in adjacent[i]:
                if k not in parent:
                    parent[k] = (i,j,sg)
                    queue.append(k)
        x=a
        while x != b:
            x,j,sg = parent[x]
            c[j] = sg
        balance = [0]*n
        for (a,b),s in zip(edges,c):
            balance[a] -= s
            balance[b] += s
        assert not any(balance)
        basis.append(c)
    Y = tuple(zip(*basis))
    cycles = []
    for mask in range(1,1<<len(edges)):
        ids = [i for i in range(len(edges)) if mask>>i&1]
        nb = defaultdict(list)
        for i in ids:
            a,b = edges[i]
            nb[a].append((b,i,1))
            nb[b].append((a,i,-1))
        if not all(len(q)==2 for q in nb.values()):
            continue
        start = x = min(nb)
        s, pending = [0]*len(edges), set(ids)
        while pending:
            opts = [(y,i,o) for y,i,o in nb[x] if i in pending]
            if not opts:
                break
            y,i,o = opts[0]
            s[i] = o
            pending.remove(i)
            x = y
        if pending:
            continue
        assert x == start
        z = tuple(s[j] for j in chords)
        assert [dot(r,z) for r in Y] == s
        cycles.append((tuple(ids),z))
    return chords,Y,cycles

def packings(nedge, cycles):
    """Maximal half-integral packings of simple cycles."""
    edge_sets = [e for e,_ in cycles]
    for m in product(range(3), repeat=len(cycles)):
        k = [0]*nedge
        for fac,es in zip(m,edge_sets):
            for e in es: k[e] += fac
        if max(k) > 2: continue
        if any(all(k[e] < 2 for e in es) for es in edge_sets): continue
        yield m

def candidate_data(Y,cycles):
    """Screen only by direct simple-cycle and cycle-packing lower bounds."""
    packed = list(packings(len(Y),cycles))
    def score(w):
        out = []
        for _,z in cycles:
            d = [dot(z,q) for q in zip(*w)]
            t = twice_g(d)
            assert t > 0 # rank-3 winding injective on the cycle space
            if 2*t >= CAP4: return None
            out.append(t)
        if any(dot(m,out)>=CAP4 for m in packed): return None
        return tuple(out)
    base = [(a,b,c) for a in FIRST for b in VEC for c in VEC
            if independent(a,b,c)]
    return [w for w in base if score(w) is not None]

def dnorm(v):
    return sum(sorted(map(abs,v),reverse=True)[:2])

def half_calibrations(Y):
    """All feasible half-integral balanced dual flows, in doubled units."""
    H = [u for u in product(range(-2,3),repeat=3) if dnorm(u)<=2]
    for a,b,c in product(H,repeat=3):
        x=tuple(zip(a,b,c))
        if all(dnorm([dot(r,t) for t in x])<=2 for r in Y):
            yield a+b+c

def residual_after_calibration(Y,W):
    left={a+b+c:(a,b,c) for a,b,c in W}
    for F in half_calibrations(Y):
        left={h:w for h,w in left.items() if dot(h,F)<5}
        if not left:
            break
    return set(left.values())

def winding_orbit(edges,Y,chords,W):
    """Representatives under cube symmetries and K4 relabelings."""
    lifts=dict(zip(edges,[(0,0,0)]*len(edges)))
    for j,w in zip(chords,W):
        lifts[edges[j]]=w
    out=set()
    for p in permutations(range(4)):
        jumped=[]
        for a,b in edges:
            u,v=p[a],p[b]
            w=lifts[min(u,v),max(u,v)]
            jumped.append(w if u<v else tuple(-x for x in w))
        H=[tuple(dot(col,q) for q in zip(*jumped)) for col in zip(*Y)]
        for s in permutations(range(3)):
            for sign in product((-1,1),repeat=3):
                out.add(tuple(tuple(z*w[i] for z,i in zip(sign,s)) for w in H))
    return out

def main():
    graphs=list(topo())
    assert len(graphs)==15
    print("index vertices edges simple_cycles screened unresolved_orbit_rows")
    for j,(n,e) in enumerate(graphs):
        ch,Y,cycles=cycle_data(n,e)
        W=candidate_data(Y,cycles)
        left=residual_after_calibration(Y,W) if W else set()
        print(j,n,len(e),len(cycles),len(W),len(left),flush=True)
        if e==((0,1),(0,2),(0,3),(1,2),(1,3),(2,3)):
            standard=((1,0,0),(0,-1,0),(-1,-1,-1))
            orbit=winding_orbit(e,Y,ch,standard)
            assert len(orbit)==192 and left<=orbit and standard in left
            assert len(left)==30
            print("K4 residuals lie in one orbit; full orbit size",len(orbit),flush=True)
        else:
            assert not left
    print("PASS: only the standard K4 winding orbit can cost less than 5/2.")

if __name__ == "__main__":
    main()
