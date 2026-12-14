"""Exact implications of the 514 bands, plus separate finite tests from two repos.
Use a pinned copy of lab/tower_envelope/Certificate.lean, see frontier_review.md.
The nodal and interpolation enclosures are distinct inputs, checked separately.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product, accumulate
import re
import sys

if not __debug__:
    raise RuntimeError('Assertions required')
source = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('.replay_9a79fe57') / 'Certificate.lean'
rows = [tuple(map(int,s.split(','))) for s in re.findall(r'⟨([0-9, -]+)⟩',source.read_text(encoding='utf8'))]
assert len(rows)==514 and all(len(row)==11 for row in rows)
assert rows[0][0]==0 and rows[-1][1]==32768
assert all(x[1]==y[0] for x,y in zip(rows,rows[1:]))
r=F('.5805096579441')
eps=F(1,10**15)
theta=eps**2/100
b=F('.58050965')
base=10**10

def slack(row,rate):
    i,j,low,high,res,_,shift,_,image,_,_=row
    return F(res+image,10**6)-(rate-b)*high-rate*F(shift,1000)

def verify_table():
    margins=[]
    for row in rows:
        i,j,low,high,_,_,shift,*_=row
        mn=low+F(shift,1000)
        mx=high+F(shift,1000)
        assert i<j and 0<mn<=mx<=base
        post=slack(row,r)-4*eps*base
        assert post>0
        margins.append((post,i,j))
        # V2(s,t) >= (W(s)-4 eps)/3. Use left endpoint of each band.
        W=F(1,2)+min(F(1,4),F(i,32768)-F(3,8))
        assert (W-4*eps)*base/3>=F('.715')*mx*r**2
        if i<=12288<j:
            assert mn>F('.6655')*base
    assert F('.715')*F('.6655')>F('.475')
    assert min(slack(row,r+F(1,10**13)) for row in rows)<0
    print('514 bands, minimum post-trim margin and column indices',min(margins))
    print('Next grid rate fails this test as intended.')

def geometry():
    a=F(336557,500000)
    k=F(4679,16384)
    h=k+F(1,256)
    g=a*(1/(2*k)-2)
    e,u,c,z=map(lambda x:F(x,10**6),[-1711,1723,916,-26])
    knots=[-F(3,8),0,F(1,4),k,h,F(5,8)]
    ts=[-F(5,4),F(3,4)]
    def p(s,t):
        v=e*t+(g*s if s<=F(1,4) else (g+2*a)*s-a/2 if s<=k else
               256*(s-k)*(u*t+c*h+z) if s<=h else u*t+c*s+z)
        A=v-a/3
        B=A+2*a*(F(1,2)+min(0,s))
        D=-2*A
        E=D-4*a*min(F(1,4),max(0,s))
        assert knots[0]<=A<=B<=knots[-1] and knots[0]<=E<=D<=knots[-1]
        val=(v-g*s-e*t)/(2*a)
        assert 0<=val<=max(0,s-F(1,4)) and val<F(1,4)
        return val
    assert (g+2*a)*k==a/2
    for x,y in zip(knots,knots[1:]):
        ds=max(abs(p(x,t)-p(y,t))/(y-x) for t in ts)
        dt=max(abs(p(s,ts[0])-p(s,ts[1]))/2 for s in (x,y))
        assert ds+dt<=2
    assert 2*max(1,abs(g)+abs(e))<=4 and 4*a<=3
    assert 9*theta/(1-16*theta)<=18*theta
    # Half of each ordinary defect reserved for the distance sum.
    assert (2*eps)**2/(72*theta)-2/(1-theta)>1
    assert (eps/2)**2/(72*theta)-2*theta/(1-theta)>eps**2/4
    assert eps**2/2-2*theta/(1-theta)>=eps**2/4
    assert eps**2/(400*(1-theta))<=eps**2/4

def log_bounds(x):
    assert 1<=x<=10
    t=(x-1)/(x+1)
    lo=2*sum(t**j/j for j in range(1,200,2))
    return lo,lo+2*t**201/(201*(1-t*t))

def constants():
    a,A=log_bounds(1/r)
    b,_=log_bounds(F(2))
    _,B=log_bounds(1/F('.475'))
    _,T=log_bounds(F(10))
    assert 8*A<F('2.08585491480')**2
    assert 8*A/b<F('2.50536707964')**2
    assert (2*B*32*T)**2*2/a < F('14.51')**4
    print('natural < 2.08585491480, binary < 2.50536707964, fourth-root cost < 14.51')

def five_term():
    ok=positive=0
    for p in product([0,1],repeat=5):
        for jumps in product([0,1],repeat=4):
            w=list(accumulate(jumps,initial=0))
            lows=[30*z+(4 if bit==0 else 22) for z,bit in zip(w,p)]
            highs=[30*z+(14 if bit==0 else 30) for z,bit in zip(w,p)]
            lb,ub=0,30
            for i in range(5):
                for j in range(i):
                    lb=max(lb,F(lows[i]-highs[j],i-j))
                    ub=min(ub,F(highs[i]-lows[j],i-j))
            if lb>=ub:
                continue
            ok+=1
            cost=p[0]+p[4]-2*p[2]
            assert cost>=0
            positive+=int(cost>0)
            if cost==0:
                offsets=[2*z+bit for z,bit in zip(w,p)]
                assert len(set(y-x for x,y in zip(offsets,offsets[1:])))==1
    assert (ok,positive)==(8,2)
    print('512 five-term patterns, 8 feasible, 2 positive defects')

def block():
    def first(u):
        return u%20<10
    def E(u,s):
        return ((s<10 and first(u) and u%20+16<s+20) or
                (10<=s<30 and s<=u+16 and u<20))
    def inside(u,s,w):
        if 10<=w<30:
            return E(u,s) and w+5<=s+20
        t=s%20
        return w<10 and w+5<=t+10 and t<w+5 and (E(u,t) if t<10 else first(u))
    count=sum(inside(*triple) for triple in product(range(40),repeat=3))
    assert count==10522
    assert all(count**2*q**3>p**3*64000**2 for p,q in [(7,24),(73,250)])
    print('Ten Frontiers T3 grid',count,'/ 64000, both comparisons pass')

verify_table()
geometry()
constants()
five_term()
block()

