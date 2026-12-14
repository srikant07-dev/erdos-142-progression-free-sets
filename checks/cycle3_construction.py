"""Exact checks for the bounded perspective construction. Standard library only."""
from cycle1_lower import Q, apply, cuts, value, bounds, add, coefficient
from itertools import product
from pathlib import Path
import json
from math import ceil, floor

if not __debug__:
    raise RuntimeError("assertions required")
C = Q("1.590885030788")
dc = Q("1e-11")
r, R = Q(".580042914029400614"), Q(".580042914029400616")
u = [[Q(n,10**29) for n in p] for p in json.loads(
        Path(__file__).with_name("cycle1_witness.json").read_text())["1.590885030788"]]
J = cuts(C)
E = Q("2e-9")

def lower(poly):
    return min(bounds(p,l,b)[0] for p,l,b in zip(poly,J,J[1:]))

def diff(p,q,k):
    return [add(a,b,-k) for a,b in zip(p,q)]

def term(j):
    z=[[Q(0)]*j+[Q(1)]]*3
    for _ in range(10):
        z=apply(C,z)
    return z

t0=term(0)
err = 4*dc
assert lower(t0)>Q('0.0008')
P0=Q(".86686")
Bseed=Q('1.933')
lo=Q(2,3)-Bseed/6
assert J[0]<lo<J[1]
H=(1-lo)/Bseed
integ=Q(0)
for a,l,b in zip(u,J,J[1:]):
    q=[Q(0)]+[x/i for i,x in enumerate(a,1)]
    integ+=value(q,b)-value(q,max(lo,l))
assert H<Q(1,2)
Hmin=Q(1,2)-H+(integ-E*(1-lo))/Bseed
d=P0*R/Hmin
assert lower(diff(t0,u,d*R**10))>err+d*R**10*E
print("Seed and terminal",float(Hmin),float(d))
MM=[(Q(1),Q(1))]
for j in range(1,4):
    t=term(j)
    ratio=value(t[-1],Q(1))/value(t0[-1],Q(1))
    l,b=Q(floor(10**5*ratio)-1,10**5),Q(ceil(10**5*ratio)+1,10**5)
    assert lower(diff(t,t0,l))>2*err
    assert lower(diff(t0,t,1/b))>(1+1/b)*err
    MM.append((l,b))
print("Preterminal moments",MM)
(m,M),(s,S),(t,T)=MM[1:]
H3=8*(2*T+6*M*S)-12*(2*s+2*m*m)+12*M-1
assert H3>0
first=Q(2,3)+s/(3*M)-H3/(162*m*m)
print("First join bound",float(first),float(first*3/4))

def psi(t):
    return Q(5,6)-(1/t-1)/32
P=Q(".82635")
H=Q(".8267")
assert first>P and psi(P)>H and psi(H)>H
assert Q(3,4)*P >Q(61,100)
G=Q(".61989")
assert Q(9,16)*P*H>G**2
beta=Q(".07645")
assert coefficient(P0*G/R)[1]<8*beta
COST=Q('3.37')
assert 4*beta**2*COST**2*16 < coefficient(R)[0]*Q('.994')**4
assert 4*beta*COST < Q("1.016")**2

# Quadratic perspectives. Distinct charts allow independent cap thresholds.
eps=Q("1e-5")
Hc,Lc=Q(2),Q(25,9)
Th,Tl=Q(1,10),Q(1,5)
def g(A,T,x):
    return A*(x*x if x<=T else T*(2*x-T))
assert g(Lc,Tl,1)==1
base=1/(4*Lc)
assert 1/(2*Lc)<Tl
span=Q(1,4)+g(Hc,Th,Q(1,2))/2+base+eps
assert span<Q(1,2)
loss=Q(9999,10000)
for A,T in [(Hc,Th),(Lc,Tl)]:
    assert 0 < A*T*T/(2*span)<Q(1,4)
assert (1-eps)**2>loss
assert eps/(2*span)>Q(1,10**18)*(1+1/(2*eps*eps))
assert bounds([0,Q(81,32),-Q(27,4)-Q(81,64),Q(27,4)],Q(0),Q(1,2))[0]>=0
surplus=add([0,Q(81,32),-Q(27,4)-Q(81,64),Q(27,4)],[-1,6,-12,8],-1)
assert bounds(surplus,Q(1,2),Q(19,16))[0]>=0
for x in (Q(19,16), Q(23,16), Q(7,4), Q(2)):
    assert 27*(x-1)**2+Q(81,32)*(2-x)-(2*x-1)**3==8*(2-x)*(x-Q(23,16))**2

# Integer upper bound for log x, x >= 1.
S=10**12
def logcore(x):
    t=(x-1)/(x+1)
    assert 0<=t<=Q(1,3)
    return ceil(S*2*(sum(t**(2*i+1)/(2*i+1) for i in range(16))+t**33/(33*(1-t*t))))
LOG2=logcore(Q(2))
def logup(x):
    assert x>=1
    k=max(0,x.numerator.bit_length()-x.denominator.bit_length()-1)
    while 2**(k+1)<=x:k+=1
    return LOG2*k+logcore(x/2**k)

N=4096
M=4*N
start=N//4
vg=[]
for i in range(start,N+1):
    p=u[int(i>J[1]*N)+int(i>J[2]*N)]
    vg.append(value(p,Q(i,N)))
vlo=[floor(S*(x-E)) for x in vg[:-1]]
vhi=[ceil(S*(x+E)) for x in vg]
assert min(vlo)>0
# Use the closed right value at 1. Bin numbers are absolute until conversion to local.
def cbin(x):
    assert Q(1,4)<=x<=1
    return min(N-1,floor(x*N))-start
def grid(direction,A,T,count):
    row=[]
    for i in range(1,count+1):
        u0=Q(i-1,M)
        u1=Q(i,M)
        a=min(1,Q(2,3)+direction*(C-direction*dc)*(u0 if direction>0 else u1))
        b=min(1,Q(2,3)+direction*(C+direction*dc)*(u1 if direction>0 else u0))
        l,r=cbin(a),cbin(b)
        assert l<=r<=l+1
        k=min(N-start,ceil(N*b)-start)
        t=min(T,u1)
        cost=logup((2*span)/(loss*A*t**2))
        if u0<T: cost+=ceil(Q(2*S,i))
        row.append((l,r,ceil(Q(vhi[k]*cost,S))))
    return row
low=grid(1,Lc,Tl,2*N)
high=grid(-1,Hc,Th,N)
def cumulative(A,rows):
    out=[0]
    for l,r,w in rows:
        out.append(out[-1]+w+max(A[l],A[r]))
    return out
def step(A):
    f=cumulative(A,low)
    g=cumulative(A,high)
    return [f[i*2]+g[i] for i in range(start+1,N+1)]
A=[0]*len(vlo)
for _ in range(12):
    T=step(A)
    phi=min(Q(t,v) for t,v in zip(T,vlo))
    A=[ceil((t-phi*v)/(M*r)) for t,v in zip(T,vlo)]
assert min(A)>=0
assert len(A)==N-start
cost=max((Q(t)/(M*r)-a)/v for a,v,t in zip(A,vlo,step(A)))
print("Upper bound for drift",float(cost),float(span))
assert cost<COST
assert cost>Q("3.35") # negative control for this certificate

def test_geometry():
    initial=Q(1,10**18)
    def potential(v,x):
        t=abs(v-Q(1,2))
        A,T=(Lc,Tl) if v<Q(1,2) else (Hc,Th)
        z=1-x/2
        f=(base+v-Q(1,2)+z*g(A,T,t/z)+eps*v*v)/span
        assert 0<=f<=1
        return f
    heights=[Q(i,16) for i in range(1,12) if i!=8]
    heights.extend([Q(1,2)+s*Q(1,10**14) for s in (-1,1)])
    cases=[0]*3
    false_cost=0
    for p,q,wrap in product(heights,heights,(0,1)):
        w=(p+q-wrap)/2
        if w<=0 or w>=Q(3,4) or w==Q(1,2):continue
        kind=2 if wrap else int((2*p-1)*(2*q-1)<0)
        A,T=(Lc,Tl) if p<Q(1,2) else (Hc,Th)
        weight=loss*A*min(abs(p-Q(1,2)),T)**2/(2*span)
        for x,y,z in product([Q(i,4) for i in range(5)],repeat=3):
            h=initial/2
            if kind==0:
                h=min(h,x+y-2*z)
                if h<0:continue
            gap=potential(p,x)+potential(q,y)-2*potential(w,z)-initial*(p-q)**2
            assert gap>=weight*h
            false_cost+=gap<h/10
            cases[kind]+=1
    assert min(cases)>0 and false_cost>0
    print("Geometry cases by branch, constant multiplier failures",cases,false_cost)
test_geometry()
print("PASS")

