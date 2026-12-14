
if not __debug__:
    raise RuntimeError("Run without -O. This check requires assertions.")

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import six_adjacent_reduced_worker_profiles as M

@lru_cache(None)
def H(a,b,c,mode=0):
    xx,yy=M.X,M.Y
    def low(i):
        return (tuple(-x for x in M.unit(i)),-34)
    if mode==1:
        M.Y=tuple(sorted(yy+((M.unit(1),30),)))
    if mode==2:
        M.X=tuple(sorted(xx+(low(2),)))
        M.Y=tuple(sorted(yy+(low(1),)))
    try:
        return M.maximize((a,b,c))[0]/8100
    finally:
        M.X,M.Y=xx,yy

P=list(product((4,6),repeat=2))
d2=tuple(max((H(u,v,w,mode)+H(10-w,4,10-u))/18 for u,w in P)
         for v,mode in ((6,0),(9,1)))
d3=tuple(max((H(v,u,w,mode)+H(9,10-u,10-w,mode))/18 for u,w in P)
         for v,mode in ((Q(34,5),0),(9,2)))
assert d2==(Q(217,1215),Q(236,1215))
assert d3==(Q(3784,18225),Q(757,3645))
print(d2,d3)

