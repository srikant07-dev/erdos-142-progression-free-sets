"""Exact finite checks accompanying cycle5_fifth_root.md. No asymptotic inference."""
from fractions import Fraction as R
from itertools import combinations, product
from collections import Counter
from math import prod
if not __debug__:
    raise RuntimeError("Run with assertions")

def constants():
    e=R(1,2**44)
    assert e*2**50==64
    assert 4*20*e*(1+e)<R(1,2**30)
    assert (5*e*2**12)**2<R(1,2**12)
    assert 3*R(1,2**15)<R(1,2**10)-R(1,2**12)
    assert 1-R(1,1024)-R(4,3)*(e+R(1,1024))>1-R(1,256)
    assert (1-R(1,2048))*(1-R(1,16384))**2*(1-R(1,256))*(1+R(1,128))>1+R(1,4096)
    assert ((1+R(1,32))/(1+R(1,128)))**10000>4
    assert 26**6<2**60
    # 90 instead of 60 in the initial draft fails. Take d=1 and u=.01.
    assert R(101,100)**90>2
    print('PASS scalar bounds and failed regularity control')

def subsets(n):
    return [t for j in range(1,n+1) for t in combinations(range(n),j)]

def sifts():
    count=zeros=0
    for n in (3,5):
        for A in subsets(n):
            for X in subsets(n):
                for q in (1,2,3):
                    # F=c*k with k the raw number of pair representations.
                    # Work in k so the common constant cancels in T/F.
                    k=[sum((a+t)%n in A for a in A) for t in range(n)]
                    Tp=R(sum(k[x-y]**q for x,y in product(X,repeat=2)),len(X)**2)
                    assert Tp>0
                    weights=Counter()
                    for shifts in product(range(n),repeat=q):
                        Y=tuple(x for x in X if all((x-t)%n in A for t in shifts))
                        weights[Y]+=1
                    denom=sum(v*len(Y)**2 for Y,v in weights.items())
                    assert denom==len(X)**2*Tp
                    # Under the tilt, empty intersections have zero weight.
                    reciprocal=R(sum(v*len(Y)*len(X) for Y,v in weights.items() if Y),denom)
                    assert reciprocal==len(A)**q/Tp
                    inv=R(0)
                    good=False
                    for Y,v in weights.items():
                        if not Y: continue
                        assert all(k[x-y]>0 for x,y in product(Y,repeat=2))
                        test=Tp*sum(R(1,k[x-y]**q) for x,y in product(Y,repeat=2))/len(Y)**2
                        inv+=test*v*len(Y)**2/denom
                        good|=(test<=4 and R(len(Y),len(X))>=Tp/(4*len(A)**q))
                    assert good
                    assert inv==R(sum(k[x-y]>0 for x,y in product(X,repeat=2)),len(X)**2)
                    zeros+=int(inv<1)
                    count+=1
    print('PASS tilted inverse moment',count,'examples including',zeros,'with zero pairs')

def tensors():
    tested=nonconstant=0
    for n in (3,5,7):
        sets=subsets(n)
        if n==7: sets=sets[::7]
        for A in sets:
            f=[sum((x+t)%n in A for x in A) for t in range(n)]
            for E in sets:
                m=len(E)
                for p in (2,4,6):
                    z=sum(f[x-y]**p for x,y in product(E,repeat=2))
                    d=sum((f[x-y]-f[x-b]-f[a-y]+f[a-b])**p
                          for x,a,y,b in product(E,repeat=4))
                    for w in range(n):
                        h=sum(f[(x-y+w)%n] for x,y in product(E,repeat=2))
                        lhs=sum((f[(x-y+w)%n]-f[(a-y+w)%n])**p
                                for x,a,y in product(E,repeat=3))
                        assert lhs**2<=d*z
                        # Translation concentration inequality, cleared denominators.
                        centered=sum((m*m*f[(x-y+w)%n]-h)**p for x,y in product(E,repeat=2))
                        assert (centered*m)**2<=2**(2*p)*d*z*m**(4*p)
                        nonconstant+=int(h!=sum(f[x-y] for x,y in product(E,repeat=2)))
                        tested+=1
    assert nonconstant>0
    # Zero self-oscillation does not suffice without a Gram law.
    # On Z/7 and E={0,1}, this symmetric test equals 1 on E-E.
    f=[1,1,0,1,1,0,1]
    assert all(f[x-y]==1 for x,y in product([0,1],repeat=2))
    assert len({f[x-y+2] for x,y in product([0,1],repeat=2)})>1
    print('PASS translated Gram estimates',tested,'cases,',nonconstant,'changed means. Non-Gram control fails.')

constants()
sifts()
tensors()

