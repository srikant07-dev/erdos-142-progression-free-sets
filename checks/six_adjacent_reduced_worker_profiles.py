"""Exact weighted planar support-function calculation, adjacent six-label case."""
if not __debug__:
    raise RuntimeError("Run without -O. This check requires assertions.")

from pathlib import Path
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from missing_label_planar_certificate import check_cancellations,unit,verts,dot
from time import monotonic
import json

# The planar labels are A=corner, B,C=leaves, after translation.
neg=tuple((tuple(-x for x in unit(i)),0) for i in range(3))
X=tuple(sorted(neg+tuple((unit(i),b) for i,b in enumerate((30,30,45)))+((unit(0,1),50),)))
Y=tuple(sorted(neg+tuple((unit(i),b) for i,b in enumerate((30,45,30)))+((unit(0,2),50),)))
C=check_cancellations()

def maximize(w):
    # Exact branch-and-bound on five planar disjunctions, now with a
    # nonuniform area objective instead of the unweighted planar theorem.
    seen=set();best=F(-1);winner=None;nodes=0
    def dfs(xb,yb):
        nonlocal best,winner,nodes
        key=(xb,yb)
        if key in seen:return
        seen.add(key);nodes+=1
        xx,yy=verts(xb),verts(yb)
        if not xx or not yy:return
        val,x,y=max((sum(w[i]*x[i]*y[i] for i in range(3)),x,y)
                    for x in xx for y in yy)
        if val<=best:return
        bad=[c for c in C if all(dot((x,y)[i],r)>b for i,r,b in c)]
        if not bad:
            best=val;winner=(x,y);return
        for i,r,b in min(bad,key=lambda c:(len(c),c)):
            if i==0:dfs(tuple(sorted(set(xb)|{(r,b)})),yb)
            else:dfs(xb,tuple(sorted(set(yb)|{(r,b)})))
    dfs(X,Y)
    assert winner is not None
    return best, winner,nodes

def main():
    out={};start=monotonic()
    for w in product((2,3),repeat=3):
        v,win,n=maximize(w)
        out[w]=(v,win,n)
        print(w,"weighted area",str(v/8100),"nodes",n,"winner",win,flush=True)
    total=max((out[w][0]+out[tuple(5-u for u in w)][0],w) for w in out)
    print("MAX VOLUME",total[0]/72900,"orientation",total[1],"elapsed",round(monotonic()-start,2),flush=True)
    with open(Path(__file__).with_name("six_adjacent_reduced_worker_profiles.json"),"w") as f:
        json.dump(dict(profiles=[dict(weights=w,weighted_area=str(v/8100),winner=[[str(u) for u in a] for a in win],nodes=n) for w,(v,win,n) in out.items()],
                       upper=str(total[0]/72900),orientation=total[1]),f,indent=2)
if __name__=="__main__":main()

