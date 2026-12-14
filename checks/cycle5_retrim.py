"""Reuse the exact cycle 4 margin and cycle 5 terminal checks at a larger trim."""
from fractions import Fraction as F
import cycle5_terminal as t
g=t.g
if not __debug__:
    raise RuntimeError('Run with assertions')
g.verify()  # lower bound 1.5e-12, then re-evaluate the exact margin below
eps=F(49,10**14)
theta=eps**2/5
upper=g.old_table()
pts=[g.S0+F(i,g.n) for i in range(g.n+1)]
v,grid=zip(*(g.intervals_and_first(x,y) for x,y in zip(pts,pts[1:])))
for _ in range(3):
    v=g.image(v,grid)
residual=min(F(a,g.scale)/g.rate**4-(g.rate-g.rho)*u-4*eps*F('1.00025')
             for a,u in zip(v,upper))
assert residual>F(15,10**15)
assert len(upper)==len(v)==2048
assert t.r0*F('.4906')>F('.8451')*g.rate
assert 9/(1-16*theta)<F('9.1')
assert min((4*eps)**2/(F('36.4')*theta)-2/(1-theta),
           eps**2/(F('36.4')*theta)-2*theta/(1-theta),
           eps**2/2-2*theta/(1-theta))>F('.09')*eps**2
assert theta/(4*(1-theta))<F('.09')*eps**2
B=t.logs(1/F('.8451'))[1]
T=t.logs(F(5))[1]+26*t.logs(F(10))[1]-2*t.logs(F('4.9'))[0]
assert T>0 and (2*B*T)**2*2/t.A<F('6.135')**4
print('PASS larger trim',eps,'residual',residual)
print('PASS block factor .8451 and fourth-root coefficient < 6.135')

