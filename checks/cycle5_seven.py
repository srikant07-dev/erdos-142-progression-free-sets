"""Exact projection of every binary label and winding pattern.
All tests are finite. The counting and optimization proof is in cycle5_seven.md.
"""
from itertools import product, accumulate
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Assertions required")

def census(n,L,U,den,weight):
    bad=[]
    feasible=0
    positive=0
    for labels in product((0,1),repeat=n):
        defect=labels[1]+labels[5]-2*labels[3] if weight else 0
        for steps in product((0,1),repeat=n-1):
            v=list(accumulate(steps,initial=0))
            a=[den*w+L[t] for t,w in zip(labels,v)]
            b=[den*w+U[t] for t,w in zip(labels,v)]
            low,high=F(0),F(den)
            for j in range(1,n):
                for i in range(j):
                    low=max(low,F(a[j]-b[i],j-i))
                    high=min(high,F(b[j]-a[i],j-i))
                if low>=high: break
            if low>=high: continue
            feasible+=1
            z=[2*w+t for t,w in zip(labels,v)]
            linear=len({x-y for x,y in zip(z,z[1:])})==1
            assert defect>=0 and (defect>0 or linear)
            positive+=int(defect>0)
            if not linear:
                bad.append(''.join(map(str,labels)))
            if den==48:
                print(n,''.join(map(str,labels)),''.join(map(str,v)),low,high,defect)
    print('den',den,'length',n,'checked',2**(2*n-1),'feasible',feasible,'positive',positive)
    return feasible,positive,sorted(bad)

for n in (7,8):
    assert census(n,[0,50],[27,80],90,False)==(6,0,[])
    ans=census(n,[0,28],[16,43],48,n==7)
    assert ans==((8,2,['0000111','1110000']) if n==7 else (6,0,[]))

def digits(q):
    return [x for x in range(q) if 48*(x+1)<=16*q or
            (48*x>=28*q and 48*(x+1)<=43*q)]

for q in range(3,501,2):
    assert 0<=31*q-48*len(digits(q))<=3*48

# Every nonconstant integer progression on a full small two-digit domain.
q=49
D=digits(q)
A={x*q+y for x in D for y in D}
V=lambda x:divmod(2*x%(q*q),q)
W=lambda x:sum(2*(x%q**j)//q**j for j in [1,2])
for n in (7,8):
    count=0
    for x in A:
        for h in range(1,(q*q-1-x)//(n-1)+1):
            xs=[x+i*h for i in range(n)]
            if not all(t in A for t in xs): continue
            if n==7 and len(set(map(W,xs)))!=1: continue
            for col in zip(*map(V,xs)):
                assert len({b-a for a,b in zip(col,col[1:])})==1
            count+=1
    assert count>0
    print('q=49 integer APs length',n,'checked',count)
def log_bounds(x):
    t=(x-1)/(x+1)
    y=2*sum(t**i/i for i in range(1,82,2))
    return y,y+2*t**83/(83*(1-t*t))
u,v=log_bounds(F(48,31))
a,b=log_bounds(F(2))
assert 216*u/b>F('5.14565564')**3 and 216*v/a<F('5.14565565')**3
print('PASS')

