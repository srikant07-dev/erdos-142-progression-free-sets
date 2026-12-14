"""Six occupied labels: adjacent missing pair. Exact continuous constraints.
Resource-bounded local component vertex enumeration, using established
five-label cyclic generator and lifted certificate in a private module.
"""
if not __debug__:
    raise RuntimeError("Run without -O. This check requires assertions.")

from pathlib import Path
from itertools import combinations, permutations
from fractions import Fraction as F
from functools import lru_cache
from time import monotonic
import argparse,json
import numpy as np
import five_label_worker_branch as B

L=(2,3,4,5,6,7)
n=len(L);m=2*n+n*(n-1)//2
pairs=list(combinations(range(n),2))
N=tuple(tuple(int(i==j) for i in range(n)) for j in range(n))
N+=tuple(tuple(-x for x in r) for r in N)
N+=tuple(tuple(int(k in p) for k in range(n)) for p in pairs)
NI={r:i for i,r in enumerate(N)}
PN={p:2*n+i for i,p in enumerate(pairs)}
A=np.array(N,dtype=np.int64)
base=[]
for i in range(3):
    b=[90]*n+[0]*n+[180]*len(pairs)
    for u,v in pairs:
        if L[u]^L[v]==1<<i:
            b[u]=b[v]=60;b[PN[u,v]]=100
    base.append(tuple(b))
base=tuple(base)
# Only the prior generator functions are reused, in this process's module
# namespace. No existing file is changed and no prior orbit is run.
B.L=L;B.n=n;B.pairs=pairs;B.PN=PN;B.base=base

def clauses():
    C={tuple((i,j,11*b) for i,j,b in c) for c in B.generate()}
    lift=B.lifted_cuts()
    return C|lift,lift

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
            out.append(tuple(p.index(i)*m+rows[j] for i in range(3) for j in range(m)))
    return out

def graph_bases(k,E,deadline):
    """All independent k-row systems for k local variables.
    Integer symbolic graph propagation; returns inverse-times-two arrays.
    """
    inds=[];mat=[]
    unit=[tuple(int(i==j) for i in range(k)) for j in range(k)]
    zero=(0,)*k
    sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
    scale=lambda a,s:tuple(s*x for x in a)
    for z,ids in enumerate(combinations(range(2*k+len(E)),k)):
        if z%1024==0 and monotonic()>deadline:raise TimeoutError("basis setup cap")
        adj=[[] for _ in range(k)];anchors=[[] for _ in range(k)]
        for j,row in enumerate(ids):
            e=unit[j]
            if row<2*k:anchors[row%k].append(e if row<k else scale(e,-1))
            else:
                a,b=E[row-2*k]
                adj[a].append((b,e));adj[b].append((a,e))
        s=[0]*k;c=[None]*k;ans=[None]*k;valid=True
        for root in range(k):
            if s[root]:continue
            s[root]=1;c[root]=zero;stack=[root];comp=[];eq=None
            while stack:
                u=stack.pop();comp.append(u)
                if anchors[u] and eq is None:
                    eq=scale(sub(anchors[u][0],c[u]),2*s[u])
                for v,e in adj[u]:
                    if not s[v]:
                        s[v]=-s[u];c[v]=sub(e,c[u]);stack.append(v)
                    elif s[v]==s[u] and eq is None:
                        eq=scale(sub(sub(e,c[u]),c[v]),s[u])
            if eq is None:valid=False;break
            for u in comp:ans[u]=tuple(s[u]*a+2*b for a,b in zip(eq,c[u]))
        if valid:inds.append(ids);mat.append(ans)
    I=np.array(inds,dtype=np.int16)
    V=np.array(mat,dtype=np.int16)
    localN=np.array(unit+[scale(u,-1) for u in unit]+[tuple(int(j in e) for j in range(k)) for e in E],dtype=np.int16)
    assert np.max(np.abs(V))<=2*k
    # Exact check of every retained inverse; small integer products.
    assert np.all(localN[I]@V==2*np.eye(k,dtype=np.int16))
    return I,V,localN

def components(b):
    # Drop pair bounds implied by unary caps, then factor across independent
    # connected components of the remaining pair graph.
    adj=[set() for _ in range(n)]
    for u,v in pairs:
        if b[PN[u,v]]<b[u]+b[v]:
            adj[u].add(v);adj[v].add(u)
    seen=set()
    for root in range(n):
        if root in seen:continue
        S={root};stack=[root]
        while stack:
            u=stack.pop()
            for v in adj[u]-S:S.add(v);stack.append(v)
        seen|=S;U=tuple(sorted(S));k=len(U)
        E=tuple((i,j) for i,j in combinations(range(k),2) if U[j] in adj[U[i]])
        rhs=tuple(b[u] for u in U)+tuple(b[n+u] for u in U)+tuple(b[PN[U[i],U[j]]] for i,j in E)
        yield U,E,rhs

def run(seconds,nodes,setup_seconds,shared=False):
    start=monotonic()
    C,lift=clauses()
    acts=actions()
    for a in acts:
        assert {tuple(sorted((a[i*m+j]//m,a[i*m+j]%m,b) for i,j,b in c)) for c in C}==C
    print("labels",L,"clauses",len(C),"lifted",len(lift),"symmetries",len(acts),"clause setup",round(monotonic()-start,2),flush=True)
    # Compute possible pair graph per coordinate once. Each actual graph
    # is a subgraph of this graph. Reuse basis arrays of the possible graph
    # (including all unary rows), and filter by actual active-pair mask.
    # Build once for each distinct graph encountered, with bounded LRU cache.
    inv=np.argsort(np.array(acts,dtype=np.int64),axis=1)
    cuts=sorted(C,key=lambda c:(len(c),c))
    k=max(map(len,cuts))
    ids=np.zeros((len(cuts),k),dtype=np.int64);rhs=np.full((len(cuts),k),-1,dtype=np.int64)
    for j,c in enumerate(cuts):
        for l,(i,r,b) in enumerate(c):ids[j,l]=i*m+r;rhs[j,l]=2*b
    # Cache only up to 4 basis arrays (worst-case ~24 MiB each as int16);
    # the local vertex cache is separately bounded.
    deadline=monotonic()+setup_seconds
    @lru_cache(maxsize=6)
    def complete(k):
        E=tuple(combinations(range(k),2))
        I,V,M=graph_bases(k,E,deadline)
        bits=np.bitwise_or.reduce(np.left_shift(np.int64(1),I.astype(np.int64)),axis=1)
        return I,V,M,bits
    if shared:
        try:
            for k in range(2,n+1):
                I,V,M,bits=complete(k)
                print('shared bases',k,len(I),'MiB',round((I.nbytes+V.nbytes+bits.nbytes)/2**20,3),flush=True)
        except TimeoutError as e:
            print('SETUP STOP',str(e),flush=True)
            return None
    deadline=monotonic()+seconds
    @lru_cache(maxsize=4)
    def bases(k,E):
        if not shared:return graph_bases(k,E,deadline)
        I,V,M,bits=complete(k)
        full=tuple(combinations(range(k),2))
        rows=list(range(2*k))+[2*k+full.index(e) for e in E]
        mask=sum(1<<i for i in rows)
        keep=(bits & ~mask)==0
        idx=np.full(len(M),-1,dtype=np.int16);idx[rows]=np.arange(len(rows))
        return idx[I[keep]],V[keep],M[rows]
    @lru_cache(maxsize=512)
    def localverts(k,E,b):
        if k==1:return np.array([[2*b[0]]],dtype=np.int64)
        I,V,M=bases(k,E)
        b=np.array(b,dtype=np.int64)
        x=(V@b[I][...,None]).reshape(-1,k)
        x=x[np.all(x@M.T<=2*b,axis=1)]
        active=x@M.T==2*b
        maximal=np.all(active[:,:k] | ((active[:,2*k:].astype(np.int64)@M[2*k:])>0),axis=1)
        x=np.unique(x[maximal],axis=0)[::-1]
        assert np.all(x>=0) and np.all(x<=1980)
        if len(x)>2048:raise TimeoutError("local vertex cap")
        return x
    @lru_cache(maxsize=512)
    def verts(b):
        X=np.zeros((1,n),dtype=np.int64)
        for U,E,rhs in components(b):
            V=localverts(len(U),E,rhs)
            if not len(V):return np.empty((0,n),dtype=np.int64)
            if len(X)*len(V)>2048:raise TimeoutError("coordinate vertex cap")
            X=np.repeat(X,len(V),axis=0)
            X[:,U]=np.tile(V,(len(X)//len(V),1))
        assert np.all(X@A.T<=2*np.asarray(b,dtype=np.int64))
        return X
    def canon(P):
        a=np.asarray(P,dtype=np.int64)[inv]
        return min(tuple(map(int,r)) for r in a)
    seen=set();leaf=0;failure=None;used=set();start=monotonic()
    target=8000000*11**3
    def dfs(P):
        nonlocal leaf,failure
        P=canon(P)
        if P in seen:return True
        if len(seen)>=nodes or monotonic()-start>seconds:
            failure={"reason":"bounded stop"};return False
        seen.add(P)
        X,Y,Z=(verts(P[i*m:(i+1)*m]) for i in range(3))
        if not len(X) or not len(Y) or not len(Z):return True
        # Chunk the vertex product to cap intermediate memory.
        if len(X)*len(Y)*len(Z)>200000000:raise TimeoutError("objective triple cap")
        val=-1;w=None
        for i in range(len(X)):
            V=(Y*X[i])@Z.T
            j,l=np.unravel_index(np.argmax(V),V.shape)
            if int(V[j,l])>val:val=int(V[j,l]);w=(X[i],Y[j],Z[l])
        if val<=target:
            leaf=max(leaf,val);return True
        u=np.concatenate([A@x for x in w]);bad=np.flatnonzero(np.all(u[ids]>rhs,axis=1))
        if not len(bad):
            failure=dict(reason="relaxation witness",volume=str(F(val,3960**3)),radii=[[str(F(int(t),22)) for t in r] for r in w])
            return False
        c=cuts[int(bad[0])];used.add(c)
        if len(seen)%1000==0:print("nodes",len(seen),"elapsed",round(monotonic()-start,2),"basis cache",bases.cache_info(),flush=True)
        def subsumed(t):
            i,j,b=t
            for ii,k,d in c:
                if ii!=i or k==j:continue
                if j<n and k>=2*n and j in pairs[k-2*n]:
                    u,v=pairs[k-2*n];other=v if u==j else u
                    if b+P[m*i+other]<=d:return True
                if j>=2*n and k<n and k in pairs[j-2*n] and b<=d:return True
            return False
        alternatives=[t for t in c if not subsumed(t)] if all(P[m*i+j]>0 for i in range(3) for j in range(n)) else c
        assert alternatives
        for i,j,b in reversed(alternatives):
            k=i*m+j;assert b<P[k];R=list(P);R[k]=b
            if not dfs(tuple(R)):return False
        return True
    try:ok=dfs(tuple(11*v for v in sum(base,())))
    except TimeoutError as e:ok=False;failure={"reason":str(e)}
    out=dict(labels=L,closed=ok,nodes=len(seen),max_leaf=str(F(leaf,3960**3)),failure=failure,clauses=len(C),lifted=len(lift),symmetries=len(acts),used=len(used),basis_cache=str(bases.cache_info()),shared=shared)
    print("RESULT",json.dumps(out),"elapsed",round(monotonic()-start,2),flush=True)
    with open(Path(__file__).with_name("six_adjacent_worker_shared_result.json" if shared else "six_adjacent_worker_result.json"),"w") as f:json.dump(out,f,indent=2)
    return out

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--seconds",type=int,default=25);p.add_argument("--nodes",type=int,default=30000);p.add_argument("--setup-seconds",type=int,default=10);p.add_argument('--shared',action='store_true')
    a=p.parse_args();run(a.seconds,a.nodes,a.setup_seconds,a.shared)

