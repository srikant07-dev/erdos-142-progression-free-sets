"""Exact five-label continuous relaxation, one bounded orbit only."""
if not __debug__:
    raise RuntimeError("Run without -O. This check requires assertions.")

from pathlib import Path
from itertools import combinations,product,permutations
from collections import deque
from functools import lru_cache
from fractions import Fraction as F
from time import monotonic
import numpy as np
import json,argparse
L=(3,4,5,6,7);n=len(L);Q=180
pairs=list(combinations(range(n),2))
N=tuple(tuple(int(i==j) for i in range(n)) for j in range(n))
N+=tuple(tuple(-x for x in r) for r in N)
N+=tuple(tuple(int(k in p) for k in range(n)) for p in pairs)
NI={r:i for i,r in enumerate(N)}
PN={p:10+i for i,p in enumerate(pairs)}
A=np.array(N,dtype=np.int64)
base=[]
for i in range(3):
    b=[90]*n+[0]*n+[180]*len(pairs)
    for u,v in pairs:
        if L[u]^L[v]==1<<i:
            b[u]=b[v]=60;b[PN[u,v]]=100
    base.append(tuple(b))
base=tuple(base)

def make_bases(i):
    # Keep only actual unary bounds and pair normals which are not globally redundant.
    # At a later node additional pair bounds may be tightened; include ALL pairs.
    # Solve x_u+x_v=b_e by signed propagation from a root in each component.
    # The 2*root value is uniquely determined by an anchor or an odd cycle.
    inds=[];mat=[]
    for ids in combinations(range(20),5):
        adj=[[] for _ in range(n)];anchors=[[] for _ in range(n)]
        for j,k in enumerate(ids):
            e=np.zeros(n,dtype=np.int64);e[j]=1
            if k<10:anchors[k%n].append((e if k<n else -e))
            else:
                u,v=pairs[k-10];adj[u].append((v,e));adj[v].append((u,e))
        s=[0]*n;c=[None]*n;ans=np.zeros((n,n),dtype=np.int64);valid=True
        for root in range(n):
            if s[root]:continue
            s[root]=1;c[root]=np.zeros(n,dtype=np.int64);stack=[root];comp=[];eq=[]
            while stack:
                u=stack.pop();comp.append(u)
                for e in anchors[u]:eq.append(2*s[u]*(e-c[u]))
                for v,e in adj[u]:
                    if not s[v]:
                        s[v]=-s[u];c[v]=e-c[u];stack.append(v)
                    elif s[v]==s[u]:
                        eq.append(s[u]*(e-c[u]-c[v]))
            if not eq:valid=False;break
            # For a square system, determining every component implies invertibility.
            # Check the candidate inverse explicitly below.
            for u in comp:ans[u]=s[u]*eq[0]+2*c[u]
        if valid:
            assert np.array_equal(A[list(ids)]@ans,2*np.eye(n,dtype=np.int64))
            inds.append(ids);mat.append(ans)
    return np.array(inds,dtype=np.int64),np.array(mat,dtype=np.int64)

@lru_cache(None)
def geometry(bits,h,q,ks):
    raw=[90*b-180*k*h//q for b,k in zip(bits,ks)]
    z=[(v-raw[0]+90)%180-90 for v in raw]
    if max(z)-min(z)>=90:return None
    return [(u,v,abs(z[u]-z[v])) for u,v in combinations(range(len(z)),2) if z[u]!=z[v]]

def generate():
    out={}
    for q,ks in ((3,(0,1,2)),(4,(0,1,2,3)),(5,(0,1,2,3)),(9,(-1,0,1,3,4,5))):
        for word in product(range(n),repeat=len(ks)):
            options=[]
            for i in range(3):
                bits=tuple((L[u]>>i)&1 for u in word)
                opts=[]
                for h in range(q):
                    g=geometry(bits,h,q,ks)
                    if g is None:continue
                    d={}
                    for u,v,b in g:
                        a,c=sorted((word[u],word[v]));j=a if a==c else PN[a,c]
                        b=b if a==c else 2*b
                        d[j]=max(d.get(j,0),b)
                    if any(base[i][j]<=b for j,b in d.items()):continue
                    opts.append((h,tuple((i,j,b) for j,b in sorted(d.items()))))
                if not opts:break
                options.append(opts)
            if len(options)<3:continue
            for val in product(*options):
                h=tuple(x[0] for x in val)
                if not any(h) or q==4 and all(x%2==0 for x in h) or q==9 and all(x%3==0 for x in h):continue
                cut=tuple(c for _,cs in val for c in cs)
                out.setdefault(cut,(q,h,ks,word))
    return out

def actions():
    out=[]
    for p in permutations(range(3)):
        for t in range(8):
            f=lambda x:sum(((x>>i)&1)<<j for j,i in enumerate(p))^t
            if set(map(f,L))!=set(L):continue
            im=[L.index(f(x)) for x in L]
            rows=[]
            for r in N:
                rr=[0]*n
                for j in range(n):rr[im[j]]=r[j]
                rows.append(NI[tuple(rr)])
            out.append(tuple(p.index(i)*20+rows[j] for i in range(3) for j in range(20)))
    return out

def lifted_cuts():
    with open(Path(__file__).with_name('four_next_worker_cut.json')) as f:rec=json.load(f)
    out=set()
    for p in permutations(range(3)):
        for t in range(8):
            f=lambda x:sum(((x>>i)&1)<<j for j,i in enumerate(p))^t
            if not set(map(f,(1,2,3,4)))<=set(L):continue
            c=[]
            for i,a,b,r in rec['cut']:
                u,v=sorted((L.index(f(a)),L.index(f(b))))
                j=u if u==v else PN[u,v]
                rhs=11*F(r);assert rhs.denominator==1
                c.append((p.index(i),j,int(rhs)))
            c=tuple(sorted(c))
            if not any(11*base[i][j]<=b for i,j,b in c):out.add(c)
    return out

def main(seconds,nodes,fast=False,lift=False):
    start=monotonic()
    I,V=make_bases(0)
    assert np.max(np.abs(V))<=8
    scale=11 if lift else 1
    C={tuple((i,j,b*scale) for i,j,b in c) for c in generate()}
    if lift:
        extra=lifted_cuts();print('lifted mixed cuts',len(extra),flush=True);C|=extra
    acts=actions()
    for a in acts:
        assert {tuple(sorted((a[i*20+j]//20,a[i*20+j]%20,b) for i,j,b in c)) for c in C}==set(C)
    print("labels",L,"bases",len(I),"clauses",len(C),"symmetries",len(acts),"setup",round(monotonic()-start,2),flush=True)
    inv=np.argsort(np.array(acts),axis=1)
    cuts=sorted(C,key=lambda c:(len(c),c))
    m=max(map(len,cuts))
    ids=np.zeros((len(cuts),m),dtype=np.int64);rhs=np.full((len(cuts),m),-1,dtype=np.int64)
    for j,c in enumerate(cuts):
        for k,(i,r,b) in enumerate(c):ids[j,k]=i*20+r;rhs[j,k]=2*b
    @lru_cache(maxsize=2048)
    def relevant(mask):
        # A pair row implied by the unary caps can be deleted without
        # changing the polytope, including its vertices.
        ok=np.array([(mask>>j)&1 for j in range(20)],dtype=bool)
        z=np.all(ok[I],axis=1)
        return I[z],V[z]
    @lru_cache(maxsize=20000)
    def verts(b):
        b=np.array(b,dtype=np.int64)
        if fast:
            mask=(1<<10)-1
            for j,(u,v) in enumerate(pairs):
                if b[10+j]<b[u]+b[v]:mask|=1<<(10+j)
            ii,vv=relevant(mask)
        else:ii,vv=I,V
        x=(vv@b[ii][...,None]).reshape(-1,n)
        x=x[np.all(x@A.T<=2*b,axis=1)]
        assert np.all(x>=0) and np.all(x<=180*scale)
        if fast:
            # Pareto-maximal vertices suffice for nonnegative trilinear objectives.
            active=x@A.T==2*b
            maximal=np.all(active[:,:n] | ((active[:,10:].astype(np.int64)@A[10:])>0),axis=1)
            x=x[maximal]
        return np.unique(x,axis=0)[::-1]
    def canon(P):
        a=np.array(P,dtype=np.int64)[inv]
        return min(tuple(map(int,r)) for r in a)
    start=monotonic()
    seen=set();leaf=0;failure=None;used=set()
    target=8000000*scale**3
    def dfs(P):
        nonlocal leaf,failure
        P=canon(P)
        if P in seen:return True
        if len(seen)>=nodes or monotonic()-start>seconds:
            failure={"reason":"bounded stop"};return False
        seen.add(P)
        X,Y,Z=(verts(P[i:i+20]) for i in (0,20,40))
        if not len(X) or not len(Y) or not len(Z):return True
        xy=(X[:,None,:]*Y[None,:,:]).reshape(-1,n)
        vals=xy@Z.T
        i,j=np.unravel_index(np.argmax(vals),vals.shape);v=int(vals[i,j])
        if v<=target:
            leaf=max(leaf,v);return True
        w=(X[i//len(Y)],Y[i%len(Y)],Z[j])
        u=np.concatenate([A@x for x in w]);bad=np.flatnonzero(np.all(u[ids]>rhs,axis=1))
        if not len(bad):
            failure=dict(reason="relaxation witness",volume=str(F(v,(360*scale)**3)),radii=[[str(F(int(t),2*scale)) for t in r] for r in w])
            return False
        # Branch on the cheapest clause; stronger constraints first to shrink early.
        c=cuts[int(bad[0])];used.add(c)
        if len(seen)%1000==0:print("nodes",len(seen),"elapsed",round(monotonic()-start,2),flush=True)
        alternatives=list(c)
        if fast:
            # If one alternative implies another throughout this node,
            # its child is contained in that other child and can be skipped.
            def subsumed(t):
                i,j,b=t
                for ii,k,d in alternatives:
                    if ii!=i or k==j:continue
                    if j<n and k>=10 and j in pairs[k-10]:
                        u,v=pairs[k-10];other=v if u==j else u
                        if b+P[20*i+other]<=d:return True
                    if j>=10 and k<n and k in pairs[j-10] and b<=d:return True
                return False
            # No mutual subsumption between distinct positive RHS of these forms
            # except with an identically zero other coordinate. Keep original
            # alternatives in that degenerate case (safe deterministic fallback).
            if all(P[i*20+j]>0 for i in range(3) for j in range(n)):
                alternatives=[t for t in alternatives if not subsumed(t)]
            assert alternatives
        for i,j,b in reversed(alternatives):
            k=i*20+j;assert b<P[k];R=list(P);R[k]=b
            if not dfs(tuple(R)):return False
        return True
    ok=dfs(tuple(v*scale for v in sum(base,())))
    out=dict(labels=L,closed=ok,nodes=len(seen),max_leaf=str(F(leaf,(360*scale)**3)),failure=failure,clauses=len(C),bases=len(I),symmetries=len(acts),used=len(used),fast=fast,lift=lift)
    print("RESULT",json.dumps(out),"elapsed",round(monotonic()-start,2),flush=True)
    with open(Path(__file__).with_name("five_label_worker_lift_result.json" if lift else "five_label_worker_fast_result.json" if fast else "five_label_worker_result.json"),"w") as f:json.dump(out,f,indent=2)
    return out
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--seconds",type=int,default=30);p.add_argument("--nodes",type=int,default=30000);p.add_argument("--fast",action="store_true");p.add_argument("--lift",action="store_true")
    a=p.parse_args();main(a.seconds,a.nodes,a.fast,a.lift)

