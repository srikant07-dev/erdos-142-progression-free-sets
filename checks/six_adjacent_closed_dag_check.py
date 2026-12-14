"""Verify the CLOSED six-label certificate as a bottom-up proof DAG.
Does not resume or modify the search. Uses the established exact basis generator
and profile constants, but independently checks every node's proof obligation:
valid upper bound or covering clause with strictly smaller verified children.
"""
if not __debug__:
    raise RuntimeError("Run without -O. This check requires assertions.")

from pathlib import Path
import gzip,json,hashlib
from functools import lru_cache
from itertools import combinations
from time import monotonic
import numpy as np
import six_adjacent_reduced_worker_search as R
S=R.S

def load(path):
    with gzip.open(Path(__file__).with_name(path),'rt',encoding='utf8') as f:return json.load(f)
def main():
    old=load('six_adjacent_reduced_worker_21689_checkpoint.json.gz')
    rec=load('six_adjacent_reduced_worker_checkpoint.json.gz')
    cuts,lift=S.clauses();assert not lift
    cuts=sorted({tuple((i,j,b//11) for i,j,b in c) for c in cuts},key=lambda c:(len(c),c))
    acts=S.actions();m,n=S.m,S.n
    assert len(cuts)==404
    for a in acts:
        assert {tuple(sorted((a[i*m+j]//m,a[i*m+j]%m,b) for i,j,b in c)) for c in cuts}==set(cuts)
    sig=hashlib.sha256(repr((R.VERSION,S.L,S.base,cuts,acts,R.PROFILES,R.TARGET)).encode()).hexdigest()
    assert old['signature']==rec['signature']==sig
    assert rec['closed'] and rec['reason']=='completed' and not rec['frontier'] and rec['witness'] is None
    assert rec['max_exact_leaf']==R.TARGET
    done=set(map(tuple,rec['done']));prev=set(map(tuple,old['done']));front=set(map(tuple,old['frontier']))
    assert len(done)==len(rec['done'])==25220 and len(prev)==21689 and len(front)==8
    assert prev<done and front<=done
    assert sum(v for k,v in rec['stats'].items() if k!='nodes')==len(done)
    inv=np.argsort(np.array(acts,dtype=np.int64),axis=1)
    def canon(P):return min(tuple(map(int,x)) for x in np.asarray(P,dtype=np.int64)[inv])
    base=sum(S.base,());root=canon(base);assert root in done
    allowed=[{v} for v in base]
    for c in cuts:
        for i,j,b in c:allowed[i*m+j].add(b)
    for P in done:
        assert len(P)==len(base) and all(v in a for v,a in zip(P,allowed)) and P==canon(P)

    # Shared exact basis tables have independently checked inverses.
    complete={}
    for k in range(2,n+1):
        edges=tuple(combinations(range(k),2))
        I,V,M=S.graph_bases(k,edges,monotonic()+120)
        mask=np.bitwise_or.reduce(np.left_shift(np.int64(1),I.astype(np.int64)),axis=1)
        complete[k]=I,V,M,mask
    @lru_cache(maxsize=32)
    def bases(k,E):
        I,V,M,mask=complete[k]
        full=tuple(combinations(range(k),2))
        rows=list(range(2*k))+[2*k+full.index(e) for e in E]
        keep=(mask & ~sum(1<<i for i in rows))==0
        idx=np.full(len(M),-1,dtype=np.int16);idx[rows]=np.arange(len(rows))
        return idx[I[keep]],V[keep],M[rows]
    @lru_cache(maxsize=2048)
    def local(k,E,b):
        if k==1:return np.array([[2*b[0]]],dtype=np.int64)
        I,V,M=bases(k,E);b=np.asarray(b,dtype=np.int64)
        x=(V@b[I][...,None]).reshape(-1,k)
        x=x[np.all(x@M.T<=2*b,axis=1)]
        # Discard dominated vertices only when some coordinate can increase.
        tight=x@M.T==2*b
        x=x[np.all(tight[:,:k]|((tight[:,2*k:].astype(np.int64)@M[2*k:])>0),axis=1)]
        return np.unique(x,axis=0)
    @lru_cache(maxsize=2048)
    def vertices(b):
        X=np.zeros((1,n),dtype=np.int64)
        for U,E,r in S.components(b):
            v=local(len(U),E,r)
            if len(v)==0:return np.empty((0,n),dtype=np.int64)
            X=np.repeat(X,len(v),axis=0);X[:,U]=np.tile(v,(len(X)//len(v),1))
        assert np.all(X>=0) and np.all(X@S.A.T<=2*np.asarray(b))
        return X
    # Independent formula for each slice bound. No call to search's planar_upper6.
    def dual(X,caps):
        ans=np.zeros(len(X),dtype=np.int64)
        for ids in R.SL:
            x=X[:,ids];c=caps[list(ids)];best=6*(x@c)
            for w,H in R.PROFILES.items():
                w=np.asarray(w,dtype=np.int64);H=int(H*360**2)
                for j in range(3):
                    t=x[:,j]*(6//w[j])
                    best=np.minimum(best,t*H+np.maximum(6*x-t[:,None]*w,0)@c)
            ans+=best
        return int(max(ans))
    def implies(P,t,u):
        i,j,b=t;ii,k,d=u
        if i!=ii:return False
        if j==k:return b<=d
        if j<n and k>=2*n and j in S.pairs[k-2*n]:
            a,z=S.pairs[k-2*n];other=z if a==j else a
            return b+P[i*m+other]<=d
        if j>=2*n and k<n and k in S.pairs[j-2*n]:
            return b<=d
        return False
    # Verify sorted DAG, not solver's DFS, choice heuristic or frontier history.
    verified=set();counts={'planar':0,'exact':0,'branch':0,'empty':0}
    leaf=0
    for ix,P in enumerate(sorted(done,key=lambda q:(sum(q),q))):
        X=vertices(P[:m])
        if not len(X):kind='empty'
        elif dual(X,4*np.asarray(P[m:m+n])*np.asarray(P[2*m:2*m+n]))<=6*R.TARGET:kind='planar'
        else:
            Y,Z=vertices(P[m:2*m]),vertices(P[2*m:])
            if not len(Y) or not len(Z):kind='empty'
            elif dual(X,Y.max(axis=0)*Z.max(axis=0))<=6*R.TARGET:kind='planar'
            else:
                val=-1
                for x in X:
                    V=(Y*x)@Z.T
                    j,k=np.unravel_index(np.argmax(V),V.shape)
                    if int(V[j,k])>val:val=int(V[j,k])
                if val<=R.TARGET:
                    kind='exact';leaf=max(leaf,val)
                else:
                    covered=False
                    for c in cuts:
                        # Any strictly tightening disjunction suffices, even
                        # when a different tied maximizer violates another one.
                        if not all(b<P[i*m+j] for i,j,b in c):continue
                        good=[]
                        for t in c:
                            i,j,b=t;k=i*m+j
                            assert b<P[k]
                            Q=list(P);Q[k]=b
                            if canon(Q) in verified:good.append(t)
                        reach=set(good)
                        for _ in c:
                            reach.update(t for t in c if any(implies(P,t,v) for v in tuple(reach)))
                        if len(reach)==len(c):
                            covered=True;break
                    assert covered,('uncovered proof node',P,val)
                    kind='branch'
        verified.add(P);counts[kind]+=1
        if (ix+1)%5000==0:print(ix+1,counts,flush=True)
    assert root in verified and verified==done and leaf==R.TARGET
    print('PASS: all',len(verified),'nodes; root covered; exact leaf',leaf,'/',360**3,counts,flush=True)
if __name__=='__main__':main()

