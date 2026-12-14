"""Direct checks of balanced triples. No optimization package required."""
from itertools import product
from collections import Counter

if not __debug__:
    raise RuntimeError("Run with assertions")

def words(q, lab, g):
    out = Counter()
    for x, y in product(range(q), repeat=2):
        z = (2*y-x) % q
        if min(lab[x], lab[y], lab[z]) < 0:
            continue
        negative = g[x]+g[z] < 2*g[y]
        out[lab[x],lab[y],lab[z],negative] += 1
    return out

def shortest(q, lab, g, r, limit):
    w = words(q,lab,g)
    threshold = max(0,2*(q-lab.count(-1))-q)**2//4
    moves = set()
    for (x,y,z,bad),n in w.items():
        if 2*r**3*n < threshold:
            continue
        step = tuple(int(t==a)-int(y==a) for t in (x,z) for a in range(r-1))
        moves.add((step,bad))
    # State tracks the two differences from middle histogram and any negative g.
    zero = (0,)*(2*r-2)
    level = {(zero,False)}
    for i in range(1,limit+1):
        nxt=set()
        for delta,b in level:
            for v,e in moves:
                s=tuple(x+y for x,y in zip(delta,v))
                if (b or e) and s==zero:
                    return i
                nxt.add((s,b or e))
        level=nxt
    return None

for r, qs, limit in [(2,[3,5,7,9],3),(3,[3,5,7],12)]:
    counts = Counter()
    example = None
    for q in qs:
        for lab in product(range(-1,r),repeat=q):
            if q-lab.count(-1)<=(q+1)//2:
                continue
            g = [(2*x)%q for x in range(q)]
            n = shortest(q,lab,g,r,limit)
            assert n is not None
            counts[n]+=1
            if n==3 and example is None:
                example = (q,lab,g)
    print(r,'labels, shortest list with a negative coordinate',sorted(counts.items()))
    if example:
        print('length three example',example)
for q in range(3,50,2):
    lab = (0,)*((q+1)//2)+(-1,)*(q//2)
    assert all(not bad for x,y,z,bad in words(q,lab,list(range(q))))
print("PASS interval boundary")

