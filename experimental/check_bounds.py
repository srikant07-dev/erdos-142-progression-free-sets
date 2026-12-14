"""Finite checks for the baseline and adaptive moment schedules. These tests do not prove asymptotic statements."""
from fractions import Fraction as F
from itertools import product
from random import Random
from math import ceil, log, floor
if not __debug__:
    raise RuntimeError("Run without -O")
rng = Random(142)
def normalize(arr):
    s=sum(arr)
    return [F(x,s) for x in arr]
def prod(a):
    z=F(1)
    for x in a: z*=x
    return z
def conv(a,b):
    return [sum(a[i]*b[(x-i)%len(a)] for i in range(len(a))) for x in range(len(a))]
def finite(n,p):
    G=range(n)
    W=n-1
    T={i for i in G if rng.randrange(2)} or {0}
    u=normalize([int(x in T) for x in G])
    nu=normalize([rng.randrange(5) for i in G] or [1])
    # Common-shift tilt with arbitrary asymmetric supports.
    U=sorted({0,1,*[i for i in G if rng.randrange(2)]})
    C=sorted({1,2,*[i for i in G if rng.randrange(2)]})
    corr=[W*sum(nu[(x+i)%n]*u[i] for i in G) for x in G]
    m=lambda k:sum(corr[(x-y)%n]**k for x in U for y in C)/F(len(U)*len(C))
    M=m(p)
    assert M>0
    Xcap,Ycap=W*max(nu), W*max(u)
    total=tx=ty=inv=F(0)
    for shifts in product(G,repeat=p):
        a=[prod(nu[(x-s)%n]/max(nu) for s in shifts) if x in U else F(0) for x in G]
        b=[prod(u[(y-s)%n]/max(u) for s in shifts) if y in C else F(0) for y in G]
        mass1,mass2=sum(a)/len(U),sum(b)/len(C)
        if not mass1*mass2: continue
        total+=mass1*mass2
        tx+=mass2
        ty+=mass1
        X,Y=normalize(a),normalize(b)
        pair=sum(X[x]*Y[y]*corr[(x-y)%n] for x in U for y in C)
        assert pair==W*sum(x*y for x,y in zip(conv(nu,Y),conv(u,X)))
        inv+=mass1*mass2*sum(X[x]*Y[y]/corr[(x-y)%n] for x in U for y in C if X[x]*Y[y])
    assert total==M*(W/(Xcap*Ycap))**p
    assert tx/total<=Xcap**p/M and ty/total<=Ycap**p/M and inv/total<=m(p-1)/M
    # Integer representation mixture and both support inequalities.
    r=p+1
    X=nu
    psi=[W*x for x in conv(u,X)]
    moment=sum(x**r for x in psi)/W
    den=moment*F(1,W**(r-1))*len(T)**r
    mixture=[F(0)]*n
    s1=s2=F(0)
    D={0,1}
    enlarged=lambda A:len({(a+b)%n for a in A for b in D})
    for offsets in product(G,repeat=r-1):
        v=(0,)+offsets
        tv={t for t in T if all((t+d)%n in T for d in v)}
        h=[prod(X[(i-d)%n] for d in v) for i in G]
        if not tv or not sum(h): continue
        mass=len(tv)*sum(h)/den
        eta=normalize(h)
        s1+=mass*W/len(tv)
        s2+=mass*enlarged([i for i in G if eta[i]])*max(eta)
        law=conv(normalize([int(i in tv) for i in G]),eta)
        mixture=[a+mass*b for a,b in zip(mixture,law)]
    assert mixture==[z**r/(W*moment) for z in psi]
    assert s1<=Ycap**r/moment
    assert s2<=Ycap**(r-1)*(enlarged([i for i in G if X[i]])*max(X))**r/moment

def orders():
    num=0
    for J in [128,1024,65536,10**9]:
        delta=F(1,1000*J)
        floor=1+F(1,J)
        for t in [floor+delta/2,floor+delta,F(3,2),2,2+delta,3,J]+[floor+F(rng.randrange(J**2),J) for _ in range(1000)]:
            q=max(floor,t-delta)
            r=ceil(q/(q-1))
            x=delta/q
            ell=4*delta
            s=(t+(4*r+4)*delta)/(1-5*delta)
            assert r<=J+1 and q-t+ell-q*x>=2*delta
            assert s*(1-ell)-t-r*ell==(4+s)*delta
            assert (s<=3 if t<2 else s<=(1+30*delta)*t)
            num+=1
    return num

def adaptive():
    ntests=0
    for J in (128,1024,65536,10**9):
        # Enclose log J between consecutive integers. The growth and
        # decrement inequalities are monotone or affine after clearing.
        for lg in (floor(log(J)),ceil(log(J))):
            m=ceil(F(J,lg))
            t0=1+F(1,m)
            for i in (0,1,2,J//2,J-1,J):
                d=F(1,1000*(i+1)*lg)
                for t in [t0,F(3,2),F(3,2)+d,2,16*m,100*m]+[t0+F(rng.randrange(99*m*J),J) for _ in range(250)]:
                    assert F(1,4*t)+t/(t+1)<1
                    if t>F(3,2):
                        q=t-d
                        r=ceil(q/(q-1))
                        assert r<=4
                        ell=4*d
                        s=(t+(4*r+4)*d)/(1-5*d)
                        assert 0<s-t<=30*d*t and s*(1-ell)-t-r*ell==(4+s)*d
                        assert q-t+ell-q*(d/q)==2*d
                    else:
                        q=t0
                        assert q-t+F(3,4)-q/16>=F(3,16)
                        s=16*m
                        assert F(s,4)-2-(m+1)*F(3,4)>F(s,8)
                    ntests+=1
    return ntests

if __name__=="__main__":
    count=0
    for n,p in product([5,7], [1,2,3]):
        for _ in range(6):
            finite(n,p)
            count+=1
    print("PASS: common-shift tilt, pairing, mixture and both cost inequalities in",count,"rational examples")
    print('PASS: baseline order updates for',orders(),'rational inputs')
    print('PASS: adaptive order updates and selection losses for',adaptive(),'rational inputs')
