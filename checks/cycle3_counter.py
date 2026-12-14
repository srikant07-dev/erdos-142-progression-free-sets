"""Exact checks for the cycle 3 entropy proof. Run with python -B cycle3_counter.py.

Rational joint distributions are cloned conditional on the whole marked edge.
Log identities use formal prime factors, with no floating-point logarithms.
Moment checks use repeated XOR convolution. The weighted support maximization
is over unions of edges, which suffice because the weights are positive.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import reduce, lru_cache
from itertools import product
from operator import or_, xor
from random import Random

if not __debug__:
    raise RuntimeError("assertions required")


@lru_cache(None)
def factors(a):
    """Prime valuations of a positive integer."""
    assert a > 0
    out = []
    t = 2
    while t * t <= a:
        v = 0
        while a % t == 0:
            v += 1
            a //= t
        if v:
            out.append((t, v))
        t += 1
    if a > 1:
        out.append((a, 1))
    return out


def marginal(law, fields):
    out = Counter()
    for row, mass in law.items():
        out[tuple(row[i] for i in fields)] += mass
    return out


def entropy_sum(*terms):
    """The formal linear combination of log primes in a sum of entropies."""
    out = Counter()
    for sign, law, fields in terms:
        for p in marginal(law, fields).values():
            for a, v in factors(p.denominator):
                out[a] += sign*p*v
            for a, v in factors(p.numerator):
                out[a] -= sign*p*v
    return {prime: coeff for prime, coeff in out.items() if coeff}


def clone(law, keylen):
    # Record rows as T, mask, U, V. keylen=1 deliberately forgets the mask.
    left, right = defaultdict(Counter), defaultdict(Counter)
    for (t, mask, u, v), mass in law.items():
        z = (t, mask)[:keylen]
        left[z][u] += mass
        right[z][v] += mass
    out = Counter()
    for z in left:
        total = sum(left[z].values())
        assert total == sum(right[z].values())
        for u, a in left[z].items():
            for v, b in right[z].items():
                out[z + (u, v)] += a*b/total
    assert sum(out.values()) == 1
    return out


def entropy_test(edges, p):
    # Canonical earlier-support mask. The signs are irrelevant here.
    k = max(x.bit_count() for x in edges)
    tuples = {row: reduce(lambda a, t: a*edges[t], row, 1)
              for row in product(edges, repeat=p) if reduce(xor, row, 0) == 0}
    z = sum(tuples.values())
    tuples = {row: Q(m, z) for row, m in tuples.items()}
    bad = 0
    count = 0
    for i in range(p):
        law = Counter()
        for row, mass in tuples.items():
            u, t, v = row[:i], row[i], row[i+1:]
            mask = t & reduce(or_, u, 0)
            assert (t ^ mask) & ~reduce(or_, v, 0) == 0
            law[t, mask, u, v] += mass
        copied = clone(law, 2)
        for fields in ((0, 1, 2), (0, 1, 3)):
            assert marginal(law, fields) == marginal(copied, fields)
        masks = defaultdict(set)
        for t, mask, u, v in copied:
            masks[t].add(mask)
            assert t & reduce(or_, u, 0) == mask
            support = reduce(or_, u+v, 0)
            assert support.bit_count() <= (p-1)*k
            assert t & ~support == 0
        assert all(len(masks[t]) <= 2**t.bit_count() for t in masks)
        count += len(copied)
        # H(T|U') + H(T|V') - H(T) = H(T|U',V') + H(mask|T)
        #                           - I(U';V') - H(mask|T,V).
        # The H(mask|T,U) term vanishes. Validate using original marginals
        # on the left and the cloned law on the right.
        T, U, V = (0,), (2,), (3,)
        assert entropy_sum(
            (1, law, T+U), (-1, law, U), (1, law, T+V), (-1, law, V),
            (-1, law, T), (-1, copied, T+U+V), (1, copied, U+V),
            (-1, law, (0, 1)), (1, law, T),
            (1, copied, U), (1, copied, V), (-1, copied, U+V),
            (1, law, (0, 1, 3)), (-1, law, T+V)) == {}
        bad += sum(bool(t & ~reduce(or_, u+v, 0)) for t, u, v in clone(law, 1))
    return count, bad


def support_max(w, budget):
    candidates = {0}
    for e in w:
        candidates |= {m | e for m in candidates if (m | e).bit_count() <= budget}
    return max(sum(x for e, x in w.items() if e & ~m == 0) for m in candidates)


def check_moment(c, w, p):
    k = max(e.bit_count() for e in w)
    sums = Counter({0: 1})
    for _ in range(p//2):
        step = Counter()
        for u, a in sums.items():
            for e, b in c.items():
                step[u ^ e] += a*b
        sums = step
    moment = sum(x*x for x in sums.values())
    lam = support_max(w, (p-1)*k)
    B = sum(Q(a*a, w[e]) for e, a in c.items())
    assert moment <= (2**k*lam*B)**(p//2)
    return int(lam < sum(w.values()))


def main():
    total = bad = 0
    for edges, p in [({1:1, 2:1, 4:1, 7:1}, 4),
                     ({3:1, 5:1, 6:1, 9:1, 10:1}, 4),
                     ({0:1, 1:2, 2:1, 3:3}, 6),
                     ({15:1, 51:1, 204:1, 240:1}, 4)]:
        n, wrong = entropy_test(edges, p)
        total += n
        bad += wrong
    assert bad > 0
    print('cloned rows, failures after erasing mask', total, bad)
    rng = Random(142)
    runs = restricted = 0
    for k in range(1, 13):
        for p in (2, 4, 6, 8):
            for _ in range(4):
                edges = {sum(1 << i for i in rng.sample(range(12*k), k)) for _ in range(12)}
                c = {e: rng.choice([-3, -2, -1, 1, 2, 3]) for e in sorted(edges)}
                w = {e: rng.randint(1, 10) for e in sorted(edges)}
                restricted += check_moment(c, w, p)
                runs += 1
    assert restricted > 100
    print('exact weighted moments, active support budgets', runs, restricted)
    print('PASS')


if __name__ == '__main__':
    main()
