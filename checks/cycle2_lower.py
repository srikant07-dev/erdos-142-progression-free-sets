"""Full affine switching check. All comparisons in the proof use integers or rational numbers."""
from cycle1_lower import Q,certify,add,affine,value,bounds,cuts
from math import comb
if not __debug__: raise RuntimeError("assertions required")
c=Q("1.590885030788")
r=Q("0.580042914029400614526782")
e=Q(1,10**11)
eps=Q(1,10**25)
for delta in (-e,e):
    certify(c+delta,r-25*eps,r-10*eps,0)
seed=certify(c,r,r+5*eps,0)
h=Q(2,3)
j,a,b,o=cuts(c)
d=4*(h-b)/c
X=[0,d,a,b,o]
assert 0<d<j and h-c/4>j
for p,l,u in zip(seed,[j,a,b],[a,b,o]):
    m,M=bounds(p,l,u)
    assert m>Q(1,5) and M<Q(11,10)
assert abs(sum(seed[-1])-1)<Q(1,10**20)
assert value(seed[0],j)>Q(".201")

def anti(P,L):
    A=[]
    for p,l in zip(P,L):
        t=[Q(0)]+[x/i for i,x in enumerate(p,1)]
        if A: t[0]=value(A[-1],l)-value(t,l)
        A.append(t)
    return A

def mul(p,k):return [x*k for x in p]
def K(P):
    A=anti(P[1:]+[[sum(P[-1])]],X[1:])
    return [mul(add(affine(A[i],h,c/2),affine(A[k],h,-c/4),-1),1/(r*c))
            for i,k in [(2,2),(2,1),(3,1),(3,0)]]

v=K([None]+seed)
def B(P):
    A=P[1:]+[[sum(P[-1])]]
    return [add(mul(affine(A[i],h,c/2),Q(1,2)),mul(affine(A[k],h,-c/4),Q(1,4)))
            for i,k in [(2,2),(2,1),(3,1),(3,0)]]

F=[ [mul(add([0]+mul(q,1/r),p,-1),1/c) for p,q in zip(v,B(v))] ]
for _ in range(4):F.append(K(F[-1]))
norms=[Q(z) for z in ('.07','.0181','.00157','.000056','.000003')]
for k,(T,m) in enumerate(zip(F,norms)):
    for p,l,u in zip(T,X,X[1:]):
        z,w=bounds(p,l,u)
        # Only J needed for tail contraction. Other ratios verified below.
        assert z> -1 and w<1
    for p,t,l,u in zip(v,T,X,X[1:]):
        for sign in (-1,1):
            poly=add(mul(p,m),t,sign)
            if l==0:
                assert poly[0]==0
                poly=poly[1:]
            w=bounds(poly,l,u)[0]
            assert w>Q(3,10**8)

# z M(z) is a polynomial on each piece of Z.
Z=[0,c*d,h,c*b,4*(h-d),Q(8,3)]
def moments(P):
    A=anti(P+[[sum(P[-1])]],X)
    return [add(affine(A[i],h,Q(1,2)),affine(A[k],h,Q(-1,4)),-1)
            for i,k in [(3,3),(3,2),(4,2),(4,1),(4,0)]]

def der(p):return [k*x for k,x in enumerate(p) if k]
Mv=moments(v)
for p,l,u in zip(Mv,Z,Z[1:]):
    if l<h: continue
    H=add(add(mul([0]+der(p),2),p,-2),[0,0]+der(der(p)),-1)
    for left,right,cap in [(h,Q('1.60'),'.102'),(Q('1.60'),Q('2'),'.092'),(Q('2'),Q('2.4'),'.076'),(Q('2.4'),Q(8,3),'.062')]:
        x,y=max(l,left),min(u,right)
        if x<y:
            assert bounds(H,x,y)[0]>Q(cap)+Q(1,10**5)
print("Curvature envelope passed.")

# On each cell, bound M and absolute M' by integer Taylor majorants at center.
from math import ceil,floor
Kgrid=240
G=10**9
S=10**40
def cell(p,i,power):
    if i==0:
        assert p[:power]==[0]*power
    if i < Kgrid*Z[1] and all(z==0 for z in p[:power]):
        p=p[power:]
        power=0
    ctr=2*i+1
    D=2*Kgrid
    assert len(p)<=36 and power<=2
    # Bound p(center) in integer-scaled units and the whole-cell derivative.
    val,deriv,ab,Dn=0,0,0,1
    for a in reversed(p):
        n=round(a*S)
        deriv=deriv*(ctr+1)+ab
        val=val*ctr+n*Dn
        ab=ab*(ctr+1)+abs(n)*Dn
        Dn*=D
    # The derivative recurrence already incorporates the factor 1/D.
    unit=S*(Dn//D)
    err=deriv+unit//10**20
    assert sum(3**j for j in range(36)) * 10**20 < S
    q=unit*i**power
    return ((val-err)*G*Kgrid**power//(unit*(i+1)**power),
            1+(abs(val)+err)*G*Kgrid**power//q)

def tab(P,derivative):
    raw=moments(P)
    out=[]
    for i in range(8*Kgrid//3):
        val=[]
        for p,l,u in zip(raw,Z,Z[1:]):
            if l*Kgrid<i+1 and u*Kgrid>i:
                if derivative:p=add([0]+der(p),p,-1)
                val.append(cell(p,i,1+int(derivative)))
        out.append((min(y[0] for y in val),max(y[1] for y in val)))
    return out
mass=[l-100 for l,_ in tab(v,False)]
derivs=[[b for _,b in tab(T,True)] for T in [v]+F[:4]]
print("Mass, drift upper",min(mass),[max(t) for t in derivs])
def drifts():
    from itertools import accumulate
    pref=[list(accumulate(t,initial=0)) for t in derivs]
    top=[[0]*4 for _ in range(3)]
    for i in range(ceil((c+e)*Kgrid)):
        x0=i*10**6//1590886
        x1=min(G,1+(i+1)*G*10**6//(1590884*Kgrid))
        for j,m in enumerate(mass):
            if 3*j*G>8*Kgrid*x1:continue
            cats=[]
            if j*G<=Kgrid*x1:cats.append(0)
            if j+1>=x0 and j<=i:cats.append(1)
            if j>=i:cats.append(2)
            if not cats:continue
            l,u=sorted((i,j))
            dd=[]
            for p,t in zip(pref,derivs):
                if u-l<=1:w=max(t[l],t[u])
                else:
                    s0=p[u]-p[l+1]
                    w=max(1+(s0+y*t[l]+z*t[u])//(u-l-1+y+z) for y in (0,1) for z in (0,1))
                dd.append(1+w*x1//G+100)
            for k in range(4):
                b=1+((dd[k+1]+ceil(norms[k+1]*dd[0]))*G)//m
                for cat in cats:
                    top[cat][k]=max(top[cat][k],b)
    return top
drift=drifts()
print("Drift per category",drift)

# Curvature losses in unnormalized K_s v, before division by rho v.
C=Q("1.591")
Bmax=Q(8,3)
def weight(t):
    return Q('.102') if t<=Q('1.60') else Q('.092') if t<=2 else Q('.076') if t<=Q('2.4') else Q('.062')

high=sum((1-Q(2*i+1,2000))*weight(t)/t**3/1000 for i in range(1000)
         for t in [C+(Bmax-C)*i/1000 + (Bmax-C)/1000])
cmin=Q("1.59088")
def loss(x,case):
    if x*cmin<=h:return Q(0)
    if case==2:return high
    def bound(s):
        y=max(s,h/x)
        assert y < cmin  # s is 0 or 1 and x*cmin > h
        # If s<h/x, integrate (u-s)/u^3 between h/x and c.
        if s>=h/x: return Q(".102")/(2*C*C*s)
        return Q(".102")*((1/y-1/cmin)-s*(1/y**2-1/cmin**2)/2)/(C-s)**2
    return min(bound(0),bound(1)) if case==0 else min(bound(1),Q('.102')/(2*C**3))

def avg(case):
    # z increases, average on [h-z/4,h+z/2] of non-decreasing minorant.
    n=480
    w=[loss(Q(i,n),case) for i in range(n+1)]
    assert all(b>=a for a,b in zip(w,w[1:]))
    step=[Q(0)]
    for t in w:step.append(step[-1]+t/n)
    def integ(x):
        k=min(n,floor(n*x))
        return step[k]+w[k]*(x-Q(k,n))
    # Divide by z. For step minorant, minimum at breakpoint in z or 0+.
    grid=set([Bmax]+[4*(h-Q(i,n)) for i in range(320)]+[2*(Q(i,n)-h) for i in range(321,n+1)])
    return min((integ(h+z/2)-integ(h-z/4))/z for z in grid)/(Q(".581")*Q(".590"))
curves=[avg(i) for i in range(3)]
assert all(type(u) is Q for u in curves)
print("Curvature per category",[float(u) for u in curves])
assert max(t[1] for t in tab(v,False))+100<590000000 and min(mass)>500000000
weights=[Q(z,1000) for z in (176,145,106)]
assert all(w*w<a for w,a in zip(weights,curves))
price=sum(max(Q(row[i],G)/w for row,w in zip(drift,weights)) for i in range(4))
price+=Q(108,10**6)/min(weights)
assert price<Q(96,1000)
assert min(weights)**2*(1-price/min(weights))>Q(1,1000)
print("Lag price with tail",float(price),"PASS")
