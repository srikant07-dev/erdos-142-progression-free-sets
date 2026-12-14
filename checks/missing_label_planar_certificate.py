"""Independent small certificate for three occupied planar antipodal boxes.

Only five explicit forbidden patterns, exact Gaussian elimination,
and exhaustive disjunction branching. No imports from discovery code.
"""
if not __debug__:
    raise RuntimeError("Run without -O. This check requires assertions.")

from fractions import Fraction as F
from itertools import product, combinations
from functools import lru_cache

CENTERS=((0,0),(90,0),(0,90))
PATTERNS=(
    (5,(1,1),(0,1,2,3),(1,1,2,2)),
    (9,(1,1),(-1,0,1,3,4,5),(1,1,1,2,2,2)),
    (5,(1,2),(0,1,2,3),(1,2,0,2)),
    (3,(1,1),(0,1,2),(0,1,2)),
    (5,(1,2),(0,1,2,3),(0,2,1,1)),
)
def unit(i,j=None):
    return tuple(int(k==i)+int(k==j) for k in range(3))

def make_clause(q,h,ks,word):
    # Independently unwrap by trying the unique lift at distance <90
    # from the first center of the translation intervals.
    out=[]
    for axis in range(2):
        centers=[CENTERS[x][axis]-180*k*h[axis]//q for k,x in zip(ks,word)]
        z=[centers[0]]
        for c in centers[1:]:
            cands=[c+180*j for j in range(-12,13) if abs(c+180*j-z[0])<90]
            assert len(cands)==1
            z.append(cands[0])
        assert max(z)-min(z)<90
        # Every pair of open intervals must intersect, sufficient on R.
        constraints={}
        for i,j in combinations(range(len(ks)),2):
            v=unit(word[i],word[j]);d=abs(z[i]-z[j])
            if d:constraints[v]=max(d,constraints.get(v,0))
        out.extend((axis,v,d) for v,d in sorted(constraints.items()))
    return tuple(out)

def check_cancellations():
    for q,h,ks,word in PATTERNS:
        if q==3:
            aps=[tuple((i+j)%3 for j in range(4)) for i in range(3)]
        elif q==5:
            aps=[(0,1,2,3),(1,3,0,2)]
        else:
            aps=[(4,0,5,1),(8,1,3,5),(0,4,8,3)]
        coeff=[0]*q
        for ap in aps:
            step=(ap[1]-ap[0])%q
            assert any(2*step*x%q for x in h)
            assert all((b-a)%q==step for a,b in zip(ap,ap[1:]))
            assert set(ap)<=set(k%q for k in ks)
            for x,c in zip(ap,(1,-1,-1,1)):coeff[x]+=c
        assert not any(coeff)
    return tuple(make_clause(*p) for p in PATTERNS)

def solve(rows):
    M=[list(map(F,r))+[F(b)] for r,b in rows]
    for j in range(3):
        i=next((i for i in range(j,3) if M[i][j]),None)
        if i is None:return
        M[i],M[j]=M[j],M[i]
        a=M[j][j];M[j]=[v/a for v in M[j]]
        for i in range(3):
            if i==j:continue
            a=M[i][j];M[i]=[x-a*y for x,y in zip(M[i],M[j])]
    return tuple(r[-1] for r in M)

def dot(x,y):return sum(a*b for a,b in zip(x,y))
@lru_cache(None)
def verts(C):
    out=set()
    for rows in combinations(C,3):
        x=solve(rows)
        if x is not None and all(dot(r,x)<=b for r,b in C):out.add(x)
    return sorted(out)

def main():
    clauses=check_cancellations()
    neg=tuple((tuple(-x for x in unit(i)),0) for i in range(3))
    X=tuple(sorted(neg+tuple((unit(i),b) for i,b in enumerate((30,30,45)))+((unit(0,1),50),)))
    Y=tuple(sorted(neg+tuple((unit(i),b) for i,b in enumerate((30,45,30)))+((unit(0,2),50),)))
    # Prove stronger bound than product by pruning at 247/810 directly.
    threshold=F(247,810)*180**2/4
    visited=set();terminal=[]
    def certify(X,Y):
        if (X,Y) in visited:return
        visited.add((X,Y))
        vx,vy=verts(X),verts(Y)
        if not vx or not vy:return
        v,x,y=max((dot(x,y),x,y) for x in vx for y in vy)
        if v<=threshold:
            terminal.append(v)
            return
        bad=[C for C in clauses if all(dot((x,y)[i],r)>b for i,r,b in C)]
        assert bad, (v,x,y)
        C=min(bad,key=lambda C:(len(C),C))
        for i,r,b in C:
            if i==0:certify(tuple(sorted(set(X)|{(r,b)})),Y)
            else:certify(X,tuple(sorted(set(Y)|{(r,b)})))
    certify(X,Y)
    assert terminal and max(terminal)<=threshold
    print("PASS: five exact cancellation clauses,",len(visited),"nodes,",
          len(terminal),"nonempty bounded leaves; area upper",4*max(terminal)/180**2)
if __name__=="__main__":main()

