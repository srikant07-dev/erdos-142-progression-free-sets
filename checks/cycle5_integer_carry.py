"""Exhaustive small cases. Search ordinary integer APs by histogram differences."""
from collections import Counter
from itertools import product
if not __debug__:
    raise RuntimeError("Run with assertions")

def search(q,r,labs,u):
    A = [i for i,a in enumerate(labs) if a>=0]
    moves = {}
    base = q*q
    for x,y in product(A, repeat=2):
        z = (2*y-x)%q
        if labs[z]<0:
            continue
        c = (x+z-2*y)//q
        h = u + int(c>0)
        for a,b in {(h-c,h),(h,h-c)}:
            X,Y,Z = x+q*a, y+q*h, z+q*b
            assert X+Z==2*Y
            def f(t,i):
                return int(labs[t%q]==i)+int(labs[t//q]==i)
            ds = tuple(f(t,i)-f(Y,i) for t in (X,Z) for i in range(r-1))
            bad = 2*x%q+2*z%q<2*(2*y%q)
            moves[ds,bad] = (X,Y,Z)
    zero=(0,)*(2*r-2)
    paths={zero:()}
    # First block must have a negative defect in the least significant digit.
    limit=5 if r==2 else r*3**(r-1)
    for n in range(1,limit+1):
        newer={}
        for (change,bad),move in moves.items():
            if n==1 and not bad: continue
            for state,path in paths.items():
                nxt=tuple(a+b for a,b in zip(state,change))
                if nxt==zero:
                    triple=[sum(t*base**j for j,t in enumerate(col))
                            for col in zip(*(path+(move,)))]
                    X,Y,Z=triple
                    assert X!=Z and X+Z==2*Y
                    assert 2*X%q+2*Z%q<2*(2*Y%q)
                    hist=[Counter(labs[t//q**j%q] for j in range(2*n)) for t in triple]
                    assert hist[0]==hist[1]==hist[2] and -1 not in hist[0]
                    return n
                if nxt not in newer:
                    newer[nxt]=path+(move,)
        paths=newer
    raise AssertionError((q,r,labs,u))

for r,qs in [(2,(3,5,7,9)),(3,(3,5,7))]:
    counts=Counter()
    for q in qs:
        for labs in product(range(-1,r),repeat=q):
            if q-labs.count(-1)<=(q+1)//2: continue
            u=next(i for i in range(q-1) if min(labs[i:i+2])>=0)
            counts[search(q,r,labs,u)]+=1
    print(r,"labels,",sum(counts.values()),"cases, block counts",sorted(counts.items()))

# Boundary even-digit example where the adjacent correction is unavailable.
# Boundary initial interval where ordinary progressions do lift.
for q in range(3,30,2):
    assert not any(i%2==0 and (i+1)%2==0 for i in range(q-1))
    A=range((q+1)//2)
    assert all(x+z==2*y for x,y,z in product(A,repeat=3) if (x+z-2*y)%q==0)
print("PASS")

