"""Exact terminal multiplier, transition Lipschitz and remainder checks."""
from fractions import Fraction as F
import cycle4_geometry as g

if not __debug__:
    raise RuntimeError('Run with assertions')
assert g.rate==F('.58050965928') and g.eps==F(1,10**13)
root=F(3,10)
slope=F('.731')
width=lambda s:min(F(1,2),F(1,3)+slope*s)
assert width(g.S0)>0
r0=None
margins=[]
for i,j,m,M,_,_,u,*_ in g.rows:
    left,right=g.S0+F(i,g.N),g.S0+F(j,g.N)
    bound=(M+F(u,1000))/g.base+F('.00025')
    margins.append(width(left)-F('.4906')*bound)
    if left<=root<right:
        r0=(m+F(u,1000))/g.base
assert min(margins)>0 and r0>F('.9999')
assert F('.4906')*r0>F('.845')*g.rate
assert min(width(g.S0+F(i,g.N))-F('.4907')*((M+F(u,1000))/g.base+F('.00025'))
           for i,j,m,M,_,_,u,*_ in g.rows)<0

# Lipschitz in sup norm. The first two pieces have slopes 0 and 1.
for t in (g.T0,g.T1):
    for s in (g.k,g.r):
        ds=(256*(g.h*t+g.c*g.r+g.d0)-g.g)/(2*g.a)
        dt=256*(s-g.k)*g.h/(2*g.a)
        assert abs(ds)+abs(dt)<=1
assert abs(g.c-g.g)+abs(g.h)<=2*g.a
for slope0 in (g.L,g.U):
    assert abs(slope0-g.g)+abs(g.e)<=2*g.a

eps=g.eps
theta=eps**2/5
assert 9/(1-16*theta)<F('9.1')
negative=(4*eps)**2/(F('36.4')*theta)-2/(1-theta)
mixed_small=eps**2/(F('36.4')*theta)-2*theta/(1-theta)
mixed_big=eps**2/2-2*theta/(1-theta)
assert min(negative,mixed_small,mixed_big)>F('.09')*eps**2
assert theta/(4*(1-theta))<F('.09')*eps**2

def logs(x):
    assert 1<=x<=10
    t=(x-1)/(x+1)
    lo=2*sum(t**i/i for i in range(1,200,2))
    return lo,lo+2*t**201/(201*(1-t*t))
A=logs(1/g.rate)[0]
B=logs(1/F('.845'))[1]
T=logs(F(5))[1]+26*logs(F(10))[1]
assert (2*B*T)**2*2/A<F('6.302')**4
print('PASS',len(margins),'bands, minimum slack',min(margins),'root lower bound',r0)
print('PASS block factor .845, fourth-root coefficient < 6.302')

