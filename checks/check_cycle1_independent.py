"""Independent rational audit of the two supplied piecewise polynomial witnesses."""
import json
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")



def taylor(p, x, step):
    """Coefficients of p(x+step*t) from the binomial theorem."""
    return [step**j * sum(comb(i, j)*p[i]*x**(i-j) for i in range(j, len(p)))
            for j in range(len(p))]


def integral(p, a, b):
    return sum(v*(b**j-a**j)/j for j, v in enumerate(p, 1))


def check(c, polys, low, high, trim):
    h = F(2,3)
    a = (1-h)*2/c
    b = (h-a)*4/c
    knots = [F(1,4), a, b, F(1), F(2)]
    assert knots == sorted(set(knots)) and 0 < c < F(5,3)
    # The final interval incorporates the actual clipped atom.
    ps = polys + [[sum(polys[2])]+[F(0)]*(len(polys[2])-1)]
    parts = list(zip(knots, knots[1:], ps))
    count = 0
    for left, right, p in parts[:3]:
        w = (right-left)/8
        for j in range(4):
            x = left+(2*j+1)*w
            l, u = h-c*x/4, h+c*x/2
            assert knots[0] <= l < u < knots[-1]
            # Scalar integral at center, clipped separately on each piece.
            k0 = sum(integral(q, max(l,s), min(u,t)) for s,t,q in parts
                     if max(l,s) < min(u,t))/c
            # Rebuild other coefficients from Leibniz differentiation.
            start, = [q for s,t,q in parts if s <= l-c*w/4 and l+c*w/4 <= t]
            end, = [q for s,t,q in parts if s <= u-c*w/2 and u+c*w/2 <= t]
            dl = taylor(start,l,-c*w/4)
            du = taylor(end,u,c*w/2)
            k = [k0]+[w*(vl+2*vu)/(4*i) for i,(vl,vu) in enumerate(zip(dl,du),1)]
            f = taylor(p,x,w)+[F(0)]
            # On |t| <= 1 subtract the absolute sum of all nonconstant terms.
            osc = sum(map(abs,f[1:]))
            assert f[0]-osc > F(1,10) and f[0]+osc < 2
            for r, sign, margin in [(low,1,4*trim),(high,-1,0)]:
                d = [sign*(a1-r*a2) for a1,a2 in zip(k,f)]
                assert d[0]-sum(map(abs,d[1:])) > margin, 'residual fails'
                count += 1
    return count


def exp_bracket(coef):
    x = -F(coef)**2/8
    assert -1 < x < 0
    upper = sum(x**j/factorial(j) for j in range(25))
    return upper+x**25/factorial(25), upper


if __name__ == '__main__':
    data = json.loads(Path(__file__).with_name('cycle1_witness.json').read_text())
    for key, last, lo, hi, eps in [
        ('1.590885',596,'2.087396825661881108','2.087396825661881112',0),
        ('1.590885030788',614,'2.087396825661881048','2.087396825661881053',F(1,10**20))
    ]:
        ps = [[F(n,10**29) for n in row] for row in data[key]]
        assert len(ps)==3 and all(len(p)==28 for p in ps)
        r = F(580042914029400000+last,10**18)
        R = r+F(1,10**18)
        n = check(F(key),ps,r,R,eps)
        assert exp_bracket(hi)[1] < r < R < exp_bracket(lo)[0]
        print(key,n,'Taylor residual enclosures and coefficient bracket passed')
        ps[1][0] += F(1,10**10)
        try:
            check(F(key),ps,r,R,eps)
        except AssertionError as error:
            assert str(error) == 'residual fails'
        else:
            raise RuntimeError('damaged coefficient accepted')
    print('PASS including two corruption tests')
