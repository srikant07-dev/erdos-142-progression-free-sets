"""Rational verification of the displacement change in cycle4_geometry.md.
Requires the two pinned data files and the separate original table replay.
"""
from array import array
from fractions import Fraction as F
from hashlib import sha256
from itertools import accumulate
from pathlib import Path
from math import floor, ceil
import re
import sys

if not __debug__:
    raise RuntimeError("Use normal Python with assertions enabled.")

path = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('.replay_9a79fe57')
table = (path/'Certificate.lean').read_bytes()
assert sha256(table).hexdigest() == 'e133d8e2ae301f67dd7e66dcf84a1a0b1b1f9e68892d0e0e625bb332faca321d'
rows = [tuple(map(int,p.split(','))) for p in re.findall(r'⟨([0-9, -]+)⟩', table.decode())]
assert len(rows)==514 and all(len(row)==11 for row in rows)
data = (path/'new_witness.bin').read_bytes()
assert sha256(data).hexdigest() == 'e71f02c4b5ca851cae7b874908db8380e8381edb8b72bf0f473b2bff0af0d6b2'
f = array('Q',data)
if sys.byteorder!='little':
    f.byteswap()

N=32768
n=2048
base=10**10
scale=10**18
a=F('.673114')
k=F(4679,16384)
r=k+F(1,256)
beta=a/(2*k)
g=beta-2*a
e,h,c,d0=[F(x,10**6) for x in (-1711,1723,916,-26)]
L=F('.00081')
U=F('.00084')
T0,T1=F('-1.25'),F('.75')
S0,S1=F('-.375'),F('.625')
rho=F('.58050965794')
rate=F('.58050965928')
eps=F(1,10**13)
assert rho<F('.58050965873')<rate

def coord(z):
    return (z-S0)*N

def at(z,t):
    x=coord(z)
    i=floor(x)
    y=(t-T0)*64
    j=min(127,floor(y))
    assert 0<=i<N and 0<=j<=y<=j+1
    def row(b):
        u=b*(N+1)+i
        return f[u]*(1-x+i)+f[u+1]*(x-i)
    return ((1-y+j)*row(j)+(y-j)*row(j+1))/base

def shape():
    A,B=-a/3,2*a/3
    for i in range(32,81):
        s=F(i,128)
        p=(at(B,s)-at(A,s)+at(A,-2*s)-at(B,-2*s))/(2*a)
        assert F('.002744')*s<=p<=F('.002746')*s
    for z,m,M in [(A,F('1.477'),F('1.503')),(B,F('-.00002'),0)]:
        i0,i1=floor(coord(z-F('.005'))),ceil(coord(z+F('.005')))
        slopes=[f[j*(N+1)+i+1]-f[j*(N+1)+i] for i in range(i0,i1) for j in range(129)]
        assert m*base<=min(slopes)*N<=max(slopes)*N<=M*base
    assert 3*F('1.477')/(2*a)>=F('3.28')
    assert 3*F('1.50302')/(2*a)<=F('3.36')
    assert max(abs(v[6]) for v in rows)<=23000
    err=4*F(23,base)/(2*a)
    assert (F('.002744')-F('3.36')*L)/4>err
    assert (F('3.28')*U-F('.002746'))/4>err
    for s in [k,r,S1]:
        for t in [T0,T1]:
            v=e*t if s==k else (e+h)*t+c*s+d0
            assert abs(v)<=F('.0022')
    assert U*S1<F('.0022')
    assert (U-g+abs(e))/(2*a)<1
    assert (L/4-g/4-e*T0)/(2*a)>0
    assert (U*S1-g*S1-e*T1)/(2*a)<F('.25')
    assert F('1.64')*(F('.0022')+U*S1)**2<F('.00002')
    print("Derivative bounds, correction jumps and displacement checks pass.")

def old_table():
    high=[]
    for i,j,m,M,res,_,u,_,img,_,_ in rows:
        assert F(res+img,10**6)>=(rho-F('.58050965'))*M+rho*F(u,1000)
        assert 0<m+F(u,1000)<=M+F(u,1000)<=base
        val=(M+F(u,1000))/base
        high.extend([val]*(j-i))
        if i<=12288<j:
            assert m+F(u,1000)>F('.6655')*base
        width=F(1,2)+min(F(1,4),S0+F(i,N))
        assert (width-4*eps)/3>F('.714')*rate**2*(val+F('.00025'))
    assert len(high)==N and N%n==0
    assert F('.714')*F('.6655')>F('.475')
    return [max(high[i*N//n:(i+1)*N//n]) for i in range(n)]

def square_mean(x,y):
    # Mean positive-part square of the affine segment from x to y.
    if y==x:
        return max(0,x)**2
    return (max(0,y)**3-max(0,x)**3)/(3*(y-x))

left=k-F(1,512)
def integral_gain(t0,t1):
    assert T0<=t0<=t1<=T1
    t=(t0+t1)/2
    pad=abs(e)*(t1-t0)/2
    assert abs(e+h)<=abs(e)
    # Lower integral of the high-displacement excess on [left,k] and [k,r].
    v0=e*t+beta*(left-k)
    v1=e*t
    v2=(e+h)*t+c*r+d0
    first=square_mean(v0-pad-U*left,v1-pad-U*k)*(k-left)
    second=square_mean(v1-pad-U*k,v2-pad-U*r)*(r-k)
    # Low-displacement deficit minus the cap correction on [k,r].
    third=square_mean(L*k-v1-pad,L*r-v2-pad)
    fourth=square_mean(L*k-v1+pad,L*r-v1-beta*(r-k)+pad)
    return F('1.64')*(first+second+max(0,third-fourth)*(r-k))

def intervals_and_first(x,y):
    if y<=F(1,4):
        lo=g*y+e*T1
        hi=g*x+e*T0
    else:
        assert x>=F(1,4)
        lo=min(beta*(x-k)+e*T1,L*x)
        hi=min(beta*(y-k)+e*T0,U*y)
    A=hi-a/3
    B=lo-a/3+2*a*(F(1,2)+min(0,x))
    E=-2*(lo-a/3)-4*a*max(0,min(F(1,4),x))
    D=-2*(hi-a/3)
    assert all(S0<=z<=S1 for z in (A,B,E,D))
    # Opposite extremes enclose the full range of each child endpoint.
    outer=(lo-a/3, hi-a/3+2*a*(F(1,2)+min(0,y)),
           -2*(hi-a/3)-4*a*max(0,min(F(1,4),y)), -2*(lo-a/3))
    assert all(S0<=z<=S1 for z in outer)
    first=integral_gain(x,y)/(2*a) if A<=left and r<=B else 0
    if E<=left and r<=D:
        first+=integral_gain(-2*y,-2*x)/(4*a)
    return [floor(first*scale),tuple((z-S0)*n for z in (A,B,E,D))]

def image(values,grid):
    pref=list(accumulate(values,initial=0))
    def prim(x):
        i=floor(x)
        return pref[i]+((x-i)*values[i] if i<n else 0)
    def mass(x,y):
        return prim(y)-prim(x) if y>x else 0
    return [floor((2*mass(A,B)+mass(E,D))/(4*a*n)) for A,B,E,D in grid]

def verify():
    shape()
    upper=old_table()
    pts=[S0+F(i,n) for i in range(n+1)]
    values,grid=zip(*(intervals_and_first(x,y) for x,y in zip(pts,pts[1:])))
    assert min(values)>=0
    m=4
    for _ in range(m-1):
        values=image(values,grid)
    wmax=F('.00002')*sum(F('.75')**j/rate**(j+1) for j in range(m))
    assert wmax<F('.00025')
    surplus=min((F(v,scale)/rate**m-(rate-rho)*u-4*eps*(1+wmax),i)
                for i,(v,u) in enumerate(zip(values,upper)))
    print("Smallest gain per unit G",float(min(F(v,scale)/rate**m/u for v,u in zip(values,upper))))
    print("Post-trim minimum residual",float(surplus[0]),"cell",surplus[1])
    assert surplus[0]>F(15,10**13)
    print("PASS",n,"cells, rate",rate,"root factor .475")
    def logs(x):
        z=(x-1)/(x+1)
        assert 0<z<1
        low=2*sum(z**i/i for i in range(1,160,2))
        return low,low+2*z**161/(161*(1-z*z))
    a0,a1=logs(1/rate)
    assert 8*a1<F('2.08585491039')**2
    assert 8*a1/logs(F(2))[0]<F('2.50536707434')**2
    assert 8*logs(1/F('.58050965873'))[0]>F('2.08585491219')**2
    assert (2*logs(1/F('.475'))[1]*28*logs(F(10))[1])**2*2/a0<F('13.57')**4
    print("Natural < 2.08585491039, binary < 2.50536707434, fourth-root < 13.57.")

if __name__=='__main__':
    verify()
