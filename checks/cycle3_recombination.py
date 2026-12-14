"""Exact finite experiments for cycle3_recombination.md in odd cyclic groups."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import prod
from cycle3_counter import marginal
if not __debug__:
    raise RuntimeError("assertions required")


def span(n, seq):
    s={0}
    for x in seq:
        s={ (t+c*x)%n for t in s for c in (-1,0,1) }
    return s


def join(original, labels):
    left,right=defaultdict(Counter),defaultdict(Counter)
    for (g,u,v),mass in original.items():
        choices=labels(g,u,v)
        assert choices and sum(choices.values())==1
        for i,c in choices.items():
            left[g,i][u]+=c*mass
            right[g,i][v]+=c*mass
    new=Counter()
    for (g,i),row in left.items():
        col=right[g,i]
        z=sum(row.values())
        assert z==sum(col.values()) and z>0
        for u,a in row.items():
            for v,b in col.items():
                new[g,u,v]+=a*b/z
    assert sum(new.values())==1
    for pair in ((0,1),(0,2)):
        assert marginal(new,pair)==marginal(original,pair)
    return new


def entropy_sum(*terms):
    # Group exactly equal log arguments, with rational coefficients.
    out=Counter()
    for sign,law,fields in terms:
        for prob in marginal(law,fields).values():
            out[prob]-=sign*prob
    return {q:c for q,c in out.items() if c}


def verify_entropy(src,dst):
    # Test H(X|U)+H(X|V)-H(X) = H(X|U',V')+I(U';V'|X)-I(U';V').
    x,u,v=(0,),(1,),(2,)
    assert not entropy_sum(
        (1,src,x+u),(-1,src,u),(1,src,x+v),(-1,src,v),(-1,src,x),
        (-1,dst,x+u+v),(1,dst,u+v),
        (-1,dst,x+u),(-1,dst,x+v),(1,dst,x),(1,dst,x+u+v),
        (1,dst,u),(1,dst,v),(-1,dst,u+v))
    # Exact comparison of mutual informations via products of rationals
    # for small laws is unnecessary for the analytic bound.


def trial(n,letters,window):
    p=4
    signs=[1,1,-1,-1]
    tups={row:prod(letters[g] for g in row)
          for row in product(letters,repeat=p) if sum(x*s for x,s in zip(row,signs))%n in window}
    z=sum(tups.values())
    total=bad=multiple=0
    for i in range(p):
        src=Counter({(row[i],row[:i],row[i+1:]):Q(m,z) for row,m in tups.items()})
        def split(g,u,v):
            candidates={a for a in span(n,u) if any((a+b+signs[i]*g)%n in window for b in span(n,v))}
            assert sum(x*s for x,s in zip(u,signs))%n in candidates
            return {t:Q(1,len(candidates)) for t in candidates}
        def packet(g,u,v):
            return any((g-t)%n in window for t in span(n,u+v))
        independent=join(src,lambda g,u,v:{0:Q(1)})
        coupled=join(src,split)
        mix=Counter({x:(independent[x]+coupled[x])/2 for x in independent.keys()|coupled.keys()})
        for law in (independent,coupled,mix):
            verify_entropy(src,law)
            total+=len(law)
        assert all(packet(*x) for x in coupled)
        fail=lambda law:sum(m for x,m in law.items() if not packet(*x))
        assert fail(coupled)==0 and 2*fail(mix)==fail(independent)
        bad+=int(fail(independent)>0)
        multiple+=sum(len(split(*x))>1 for x in src)
        # Conditional independence is an exact identity for the first coupling.
        gx=marginal(src,(0,))
        gu=marginal(src,(0,1))
        gv=marginal(src,(0,2))
        for (g,u,v),mass in independent.items():
            assert mass*gx[g,]==gu[g,u]*gv[g,v]
    return len(tups),total,bad,multiple


if __name__=="__main__":
    results=[trial(13,{1:1,2:2,5:1,6:3},{0}),
             trial(17,{1:1,3:2,4:1,6:1,8:1},{0,1,16}),
             trial(21,{1:2,2:1,3:2,7:1,8:1},{0,1,20})]
    print("relations, joined rows, independent failures by position, nonsingleton certificates",results)
    # The first and last laws are controls. Only the middle one fails,
    # at both internal splits. No endpoint split can fail.
    assert results==[(36,1056,0,68),(137,3546,2,404),(169,3668,0,482)]
    print("PASS")
