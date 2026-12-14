"""Checkpointable, planar-profile-pruned six-label adjacent-complement search.
Only new traversal; old runs have no frontier. Exact integer arithmetic.
"""
if not __debug__:
    raise RuntimeError("Run without -O. This check requires assertions.")

from itertools import combinations,product
from functools import lru_cache
from fractions import Fraction as F
from time import monotonic
from pathlib import Path
import argparse,gzip,json,hashlib
import numpy as np
import six_adjacent_worker_branch as S

# Weighted planar support functions independently certified by profiles.py.
# Coordinates A=corner, B,C=leaves. The units below are 360^2*area.
PROFILES={(2,2,2):F(247,405),(2,2,3):F(23,30),(2,3,2):F(23,30),
          (2,3,3):F(68,81),(3,2,2):F(289,405),(3,2,3):F(227,270),
          (3,3,2):F(227,270),(3,3,3):F(247,270)}
W=np.array(list(PROFILES),dtype=np.int64)
H=np.array([int(v*360**2) for v in PROFILES.values()],dtype=np.int64)
assert all((v*360**2).denominator==1 for v in PROFILES.values())
SL=((4,0,2),(5,1,3))
TARGET=8000000
VERSION="planar-dual-v1"
PATH=Path(__file__).with_name("six_adjacent_reduced_worker_checkpoint.json.gz")

def planar_upper6(X,caps):
    """6 times an upper bound on objective, at one or more x vertices.
    caps[j] bounds Y_j Z_j. For nonnegative t,
    X.a <= t H(w) + sum (X_j-t*w_j)_+ caps_j.
    Optimize t over all 3 breakpoints and zero. All t*6 are integral.
    """
    u=np.zeros(len(X),dtype=np.int64)
    for ix in SL:
        v=X[:,ix];a=caps[list(ix)]
        best=6*(v@a)
        for w,h in zip(W,H):
            for j in range(3):
                t6=v[:,j]*(6//int(w[j]))
                q=t6*h+np.maximum(6*v-t6[:,None]*w,0)@a
                best=np.minimum(best,q)
        u+=best
    return int(np.max(u))

def run(seconds,nodes,setup,resume):
    C,lift=S.clauses();assert not lift
    assert all(b%11==0 for c in C for i,j,b in c)
    C={tuple((i,j,b//11) for i,j,b in c) for c in C}
    cuts=sorted(C,key=lambda c:(len(c),c))
    acts=S.actions();m=S.m;n=S.n;A=S.A
    sig=hashlib.sha256(repr((VERSION,S.L,S.base,cuts,acts,PROFILES,TARGET)).encode()).hexdigest()
    inv=np.argsort(np.array(acts,dtype=np.int64),axis=1)
    def canon(P):
        a=np.asarray(P,dtype=np.int64)[inv]
        return min(tuple(map(int,r)) for r in a)
    k=max(map(len,cuts));ids=np.zeros((len(cuts),k),dtype=np.int64)
    rhs=np.full((len(cuts),k),-1,dtype=np.int64)
    for j,c in enumerate(cuts):
        for l,(i,r,b) in enumerate(c):ids[j,l]=i*m+r;rhs[j,l]=2*b
    # Exact checkpoint stores all processed canonical states and outstanding
    # canonical states. Nothing is removed until all children are queued.
    if resume:
        with gzip.open(PATH,'rt',encoding='utf-8') as f:rec=json.load(f)
        assert rec['signature']==sig and rec['version']==VERSION
        frontier=[tuple(p) for p in rec['frontier']]
        done={tuple(p) for p in rec['done']}
        stats=rec['stats'];leaf=rec['max_exact_leaf']
        assert len(frontier)==len(set(frontier)) and not (set(frontier)&done)
        assert len(done)==stats['nodes']
        if rec['closed']:
            assert not frontier and rec['witness'] is None
            print("Already closed. Use six_adjacent_closed_dag_check.py for verification.")
            return
    else:
        assert not PATH.exists(),"checkpoint exists; use --resume"
        frontier=[canon(sum(S.base,()))];done=set();leaf=0
        stats=dict(nodes=0,planar_prunes=0,exact_prunes=0,branches=0,empty=0)
    pending=set(frontier)
    def save(reason,witness=None):
        rec=dict(version=VERSION,signature=sig,labels=S.L,frontier=frontier,done=sorted(done),
                 stats=stats,max_exact_leaf=leaf,reason=reason,witness=witness,
                 closed=not frontier and witness is None)
        tmp=PATH.with_suffix('.tmp')
        with gzip.open(tmp,'wt',encoding='utf-8',compresslevel=3) as f:json.dump(rec,f,separators=(',',':'))
        tmp.replace(PATH)
        print("CHECKPOINT",reason,stats,"frontier",len(frontier),"bytes",PATH.stat().st_size,
              "max exact leaf",F(leaf,360**3),"witness",witness,flush=True)
    deadline=monotonic()+setup
    complete={}
    try:
        for k in range(2,n+1):
            E=tuple(combinations(range(k),2));I,V,M=S.graph_bases(k,E,deadline)
            bits=np.bitwise_or.reduce(np.left_shift(np.int64(1),I.astype(np.int64)),axis=1)
            complete[k]=(I,V,M,bits)
    except TimeoutError as e:
        save(str(e));return
    @lru_cache(maxsize=12)
    def bases(k,E):
        I,V,M,bits=complete[k];full=tuple(combinations(range(k),2))
        rows=list(range(2*k))+[2*k+full.index(e) for e in E]
        mask=sum(1<<i for i in rows);keep=(bits & ~mask)==0
        idx=np.full(len(M),-1,dtype=np.int16);idx[rows]=np.arange(len(rows))
        return idx[I[keep]],V[keep],M[rows]
    @lru_cache(maxsize=1024)
    def local(k,E,b):
        if k==1:return np.array([[2*b[0]]],dtype=np.int64)
        I,V,M=bases(k,E);b=np.asarray(b,dtype=np.int64)
        x=(V@b[I][...,None]).reshape(-1,k)
        x=x[np.all(x@M.T<=2*b,axis=1)]
        tight=x@M.T==2*b
        maximal=np.all(tight[:,:k] | ((tight[:,2*k:].astype(np.int64)@M[2*k:])>0),axis=1)
        x=np.unique(x[maximal],axis=0)[::-1]
        assert np.all(x>=0) and np.all(x<=180)
        if len(x)>2048:raise TimeoutError("local vertex cap")
        return x
    @lru_cache(maxsize=1024)
    def verts(b):
        X=np.zeros((1,n),dtype=np.int64)
        for U,E,r in S.components(b):
            v=local(len(U),E,r)
            if not len(v):return np.empty((0,n),dtype=np.int64)
            if len(X)*len(v)>2048:raise TimeoutError("coordinate vertex cap")
            X=np.repeat(X,len(v),axis=0);X[:,U]=np.tile(v,(len(X)//len(v),1))
        assert np.all(X@A.T<=2*np.asarray(b))
        return X
    def alternatives(c,P):
        if not all(P[i*m+j]>0 for i in range(3) for j in range(n)):return list(c)
        def subsumed(t):
            i,j,b=t
            for ii,k,d in c:
                if ii!=i or k==j:continue
                if j<n and k>=2*n and j in S.pairs[k-2*n]:
                    u,v=S.pairs[k-2*n];other=v if u==j else u
                    if b+P[m*i+other]<=d:return True
                if j>=2*n and k<n and k in S.pairs[j-2*n] and b<=d:return True
            return False
        a=[t for t in c if not subsumed(t)];assert a
        return a
    def evaluate(P):
        nonlocal leaf
        X=verts(P[:m])
        if not len(X):return 'empty',[]
        # Product caps use exact coordinate bounds, then planar dual bounds.
        caps=4*np.asarray(P[m:m+n],dtype=np.int64)*np.asarray(P[2*m:2*m+n],dtype=np.int64)
        if planar_upper6(X,caps)<=6*TARGET:return 'planar_prunes',[]
        Y,Z=verts(P[m:2*m]),verts(P[2*m:])
        if not len(Y) or not len(Z):return 'empty',[]
        if len(X)*len(Y)*len(Z)>200000000:raise TimeoutError("objective triple cap")
        # Use the stronger coordinate maxima now that Y,Z are available.
        caps=Y.max(axis=0)*Z.max(axis=0)
        if planar_upper6(X,caps)<=6*TARGET:return 'planar_prunes',[]
        val=-1;w=None
        for x in X:
            V=(Y*x)@Z.T
            j,l=np.unravel_index(np.argmax(V),V.shape)
            if int(V[j,l])>val:val=int(V[j,l]);w=(x,Y[j],Z[l])
        if val<=TARGET:
            leaf=max(leaf,val);return 'exact_prunes',[]
        u=np.concatenate([A@v for v in w]);bad=np.flatnonzero(np.all(u[ids]>rhs,axis=1))
        if not len(bad):
            return 'witness',dict(volume=str(F(val,360**3)),radii=[[str(F(int(t),2)) for t in v] for v in w])
        # New branching: choose fewest non-subsumed alternatives, breaking ties
        # by total normalized depth of tightening (integer absolute units).
        choices=[]
        for j in bad:
            c=cuts[int(j)];a=alternatives(c,P)
            depth=sum(P[i*m+r]-b for i,r,b in a)
            choices.append((len(a),-depth,c,a))
        a=min(choices)[-1]
        children=set()
        for i,j,b in a:
            k=i*m+j;assert b<P[k]
            r=list(P);r[k]=b;children.add(canon(tuple(r)))
        return 'branches',sorted(children,key=lambda p:(sum(p),p),reverse=True)
    start=monotonic();initial=stats['nodes']
    reason='completed';witness=None
    while frontier:
        if stats['nodes']-initial>=nodes or monotonic()-start>=seconds:
            reason='bounded stop';break
        P=frontier[-1]
        try:kind,children=evaluate(P)
        except TimeoutError as e:reason=str(e);break
        if kind=='witness':
            witness=children;reason='relaxation witness';break
        frontier.pop();pending.remove(P)
        # All descendants have smaller invariant sum than the node.
        for r in children:
            assert sum(r)<sum(P)
            if r not in done and r not in pending:frontier.append(r);pending.add(r)
        done.add(P);stats['nodes']+=1;stats[kind]+=1
        if (stats['nodes']-initial)%5000==0:save('periodic')
    save(reason,witness)
    print("elapsed",round(monotonic()-start,2),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--seconds',type=int,default=25);p.add_argument('--nodes',type=int,default=60000)
    p.add_argument('--setup',type=int,default=20);p.add_argument('--resume',action='store_true')
    a=p.parse_args();run(a.seconds,a.nodes,a.setup,a.resume)

