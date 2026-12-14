"""Finite tests for cycle4_carry.md. Run with python -B cycle4_carry.py."""
from itertools import permutations, product

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def violations(q, A, h, g):
    total = 0
    for x, y in product(A, repeat=2):
        z = (2*y-x) % q
        if z in A:
            dh = h[x] + h[z] - 2*h[y]
            total += dh < 0 or (dh == 0 and g[x]+g[z] != 2*g[y])
    return total


def lower(q, m):
    return max(0, 2*m-q)**2 // 4


def check_rank():
    counts = 0
    for q in range(2, 9):
        for m in range(q+1):
            for order in permutations(range(q), m):
                rank = {a:j for j, a in enumerate(order)}
                count = sum(rank.get((2*y-x) % q, q) < rank[y]
                            for y in order for x in order[:rank[y]])
                assert count >= lower(q, m)
                counts += 1
    print(counts, "ordered supports through modulus 8")


def check_intervals():
    for q in range(2, 102):
        h = [2*i//q for i in range(q)]
        g = [2*i % q for i in range(q)]
        for m in range(q+1):
            assert violations(q, range(m), range(q), range(q)) == lower(q, m)
        assert violations(q, range((q+1)//2), h, g) == 0
    print("Interval equality through modulus 101")


def check_triples():
    for m in range(1, 1001):
        q = 2*m+1
        first = [(t,m+1+t,t+1) for t in range(m-1)]
        second = []
        for u in range(m):
            if u == m-1 and m % 2 == 0:
                continue
            z = m+1+u
            ys = [((u+b+z)*(m+1)) % q for b in (0,1)]
            if u+z == q-1:
                assert max(ys) <= m
                continue
            (b,) = [b for b in (0,1) if ys[b] > m]
            second.append((u+b,ys[b],z))
        for block, pattern in ((first,(0,1,0)),(second,(0,1,1))):
            assert len(block) == m-1
            assert all((x+z-2*y) % q == 0 for x,y,z in block)
            for j, high in enumerate(pattern):
                support = {triple[j] for triple in block}
                assert len(support) == m-1
                assert support <= set(range(m+1, q) if high else range(m))
    print("Forbidden families for odd q through 2001")


def check_blocks(q, p):
    h = [2*i//q for i in range(q)]
    a = [2*u//p for u in range(p)]
    b = [2*u % p for u in range(p)]
    sections = []
    for mask in range(1 << p):
        row = [u for u in range(p) if mask >> u & 1]
        if not violations(p, row, a, b):
            sections.append(row)
    tested = passed = best = 0
    for rows in product(sections, repeat=q):
        A = {x+q*u for x in range(q) for u in rows[x]}
        tested += 1
        # Only the sign condition in the first coordinate, including real carries.
        if any(h[x % q]+h[z % q] < 2*h[y % q]
               for x,y in product(A, repeat=2)
               if (z := (2*y-x) % (q*p)) in A):
            continue
        for x,y in product(range(q), repeat=2):
            z = (2*y-x) % q
            if h[x]+h[z] < 2*h[y]:
                assert len(rows[x])+len(rows[y])+len(rows[z]) <= p+1
        assert 6*len(A) <= (2*q+3)*(p+1)
        passed += 1
        best = max(best, len(A))
    print("q,p", q, p, "tested", tested, "passed", passed, "largest", best)


if __name__ == "__main__":
    check_rank()
    check_intervals()
    check_triples()
    for q,p in [(3,5), (5,3), (3,7)]:
        check_blocks(q, p)
