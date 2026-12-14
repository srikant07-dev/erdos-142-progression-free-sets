"""Three-piece exact polynomial certificates for the one-height construction."""
from fractions import Fraction as Q
from math import comb
from decimal import Decimal as D, getcontext, localcontext
from itertools import zip_longest

if not __debug__:
    raise RuntimeError("Run with assertions enabled")



def add(p, q, r=1):
    return [x+r*y for x,y in zip_longest(p,q,fillvalue=0)]


def value(p,x):
    y=0
    for a in reversed(p):
        y=y*x+a
    return y


def affine(p,b,m):
    # p(b+m*x)
    out=[]
    for a in reversed(p):
        out=add([a]+[m*x for x in out],[b*x for x in out])
    return out


def cuts(c):
    o=c**0
    a=2/(3*c)
    b=4*(2*o/3-a)/c
    return o/4,a,b,o


def apply(c, pieces):
    j,a,b,o=cuts(c)
    h=2*o/3
    assert j<h-c/4<a<h-c/16<b<h+c/8<o<h+c/2
    # continuous primitive with arbitrary constant
    prim=[]
    for x,p in zip((j,a,b,o),[*pieces,[value(pieces[-1],o)]]):
        t=[o*0]+[v/i for i,v in enumerate(p,1)]
        if prim:
            t[0]=value(prim[-1],x)-value(t,x)
        prim.append(t)
    up=affine(prim[2],h,c/2)
    tail=affine(prim[3],h,c/2)
    low=affine(prim[1],h,-c/4)
    foot=affine(prim[0],h,-c/4)
    return [[x/c for x in add(p,q,-1)] for p,q in [(up,low),(tail,low),(tail,foot)]]


def propose(c,n=27):
    u=[[D(1)]]*3
    for _ in range(n):
        v=apply(c,u)
        r=sum(v[-1])
        u=[[z/r for z in p] for p in v]
    return r,u

def bounds(p,left,right):
    # convert to Bernstein in parameter z=(x-left)/(right-left)
    v=affine(p,left,right-left)
    n=len(v)-1
    w=[a/comb(n,i) for i,a in enumerate(v)]
    ctrl=[sum(comb(k,i)*a for i,a in enumerate(w[:k+1])) for k in range(n+1)]
    return min(ctrl),max(ctrl)


def certify(c, lower, upper, trim):
    with localcontext() as ctx:
        ctx.prec=50
        _,seed=propose(D(c.numerator)/D(c.denominator))
    scale=10**29
    u=[[Q(round(Q(a)*scale),scale) for a in p] for p in seed]
    v=apply(c,u)
    vertices=cuts(c)
    lowmargin=[]
    highmargin=[]
    for p,q,x,y in zip(u,v,vertices,vertices[1:]):
        lo,hi=bounds(p,x,y)
        assert lo>Q(1,10) and hi<2
        lowmargin.append(bounds(add(q,p,-lower),x,y)[0])
        highmargin.append(bounds(add(q,p,-upper),x,y)[1])
    print(f'{c} bounds {lower}, {upper}. Exact margins rounded for display: {float(min(lowmargin)):.4g}, {float(-max(highmargin)):.4g}')
    assert min(lowmargin)>4*trim and max(highmargin)<0
    return u


def coefficient(rate):
    z=(1-rate)/(1+rate)
    n=28
    s=16*sum(z**(2*i+1)/(2*i+1) for i in range(n))
    return s,s+16*z**(2*n+1)/((2*n+1)*(1-z*z))


if __name__=='__main__':
    r0,R0,r1,R1=(Q(580042914029400000+x,10**18) for x in (596,597,614,615))
    trim=Q(1,10**20)
    certify(Q('1.590885'),r0,R0,0)
    certify(Q('1.590885030788'),r1,R1,trim)
    assert R0<r1
    assert coefficient(R0)[0]>Q('2.087396825661881108')**2
    assert coefficient(r1)[1]<Q('2.087396825661881053')**2
    assert coefficient(R1)[0]>Q('2.087396825661881048')**2
    assert coefficient(r0)[1]<Q('2.087396825661881112')**2
    getcontext().prec=28
    for rate in (r0,R0,r1,R1):
        a,b=coefficient(rate)
        print((D(a.numerator)/D(a.denominator)).sqrt(), (D(b.numerator)/D(b.denominator)).sqrt())
    try:
        certify(Q('1.590885'),r1,R1,trim)
    except AssertionError:
        print("Negative control passed: old slope rejected at new target.")
    else:
        raise RuntimeError('Invalid rate accepted')
    print('PASS')
