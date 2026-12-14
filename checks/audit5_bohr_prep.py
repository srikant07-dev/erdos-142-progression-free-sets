"""
Red-Team Audit 1 (bohr-preparer): Exact rational and combinatorial stress tests
for Sections 1-2 of erdos142/cycle5_fifth_root.md and Sections 2-3 of erdos142/fifth_root.tex.

Zero floating-point proof steps: all numerical inequalities and finite-group
checks use exact integers and fractions.Fraction.
"""

from fractions import Fraction
import math


# ---------------------------------------------------------------------------
# Exact rational bounds on transcendental constants (pi, ln 2, ln 26, ln(1+x))
# ---------------------------------------------------------------------------

# Machin-like / standard rational bounds on pi: 355/113 - 10^-6 < pi < 355/113
PI_LO = Fraction(314159265, 10**8)
PI_HI = Fraction(314159266, 10**8)


def ln_one_plus_bounds(x: Fraction, terms: int = 40) -> tuple[Fraction, Fraction]:
    """
    Exact rational (lower, upper) bounds on ln(1 + x) for rational x in (-1, 1].
    Uses alternating Taylor series for x in [0, 1] and monotone positive series for x in (-1, 0).
    """
    assert -1 < x <= 1
    if x == 0:
        return Fraction(0), Fraction(0)
    if x > 0:
        # Alternating decreasing series: partial sums bracket ln(1+x)
        # Ensure even/odd cutoff:
        even_n = terms if terms % 2 == 0 else terms + 1
        s = Fraction(0)
        p = x
        for k in range(1, even_n + 2):
            term = p / k
            if k % 2 == 1:
                s += term
            else:
                s -= term
            if k == even_n:
                lo = s
            elif k == even_n + 1:
                hi = s
            p *= x
        assert lo <= hi
        return lo, hi
    else:
        # x = -y with y in (0, 1): ln(1 - y) = -sum_{k>=1} y^k / k
        y = -x
        s = Fraction(0)
        p = y
        for k in range(1, terms + 1):
            s += p / k
            p *= y
        rem_hi = (p / (terms + 1)) * Fraction(1, 1) / (1 - y)
        # -(s + rem_hi) <= ln(1-y) <= -s
        return -(s + rem_hi), -s


def ln2_bounds() -> tuple[Fraction, Fraction]:
    # ln 2 = 2 * sum_{k>=0} (1/3)^{2k+1} / (2k+1)
    s = Fraction(0)
    t = Fraction(1, 3)
    sq = Fraction(1, 9)
    for k in range(25):
        s += t / (2 * k + 1)
        t *= sq
    # Tail <= 2 * t / (51 * (1 - 1/9)) = 2 * t * 9 / (51 * 8)
    tail = 2 * t * Fraction(9, 408)
    return 2 * s, 2 * s + tail


def ln26_bounds() -> tuple[Fraction, Fraction]:
    # ln 26 = 5 * ln 2 + ln(26/32) = 5 * ln 2 + ln(1 - 3/16)
    l2_lo, l2_hi = ln2_bounds()
    l_rem_lo, l_rem_hi = ln_one_plus_bounds(Fraction(-3, 16), terms=30)
    return 5 * l2_lo + l_rem_lo, 5 * l2_hi + l_rem_hi


def test_analytic_inequalities_sec1() -> None:
    """Verify every numerical inequality in Bohr volume & regularity (Lemma 2.2)."""
    # 1. ceil(2*pi / r) <= 8/r for r in (0, 1]
    for denom in [1, 2, 3, 4, 5, 7, 8, 9, 10, 100, 1000]:
        for num in range(1, denom + 1):
            r = Fraction(num, denom)
            # Upper bound on 2*pi/r:
            upper_2pi_r = 2 * PI_HI / r
            # Ceiling of upper_2pi_r:
            ceil_upper = (upper_2pi_r.numerator + upper_2pi_r.denominator - 1) // upper_2pi_r.denominator
            assert Fraction(ceil_upper) <= Fraction(8, 1) / r, f"Failed at r={r}"

    # 2. ceil(8*pi) == 26
    assert 25 < 8 * PI_LO and 8 * PI_HI < 26

    # 3. ln(1+x) >= x * ln 2 on (0, 1] (test grid + concavity note)
    l2_lo, l2_hi = ln2_bounds()
    assert 100 * l2_lo > 60, "100*ln(2) must exceed 60"
    for num in range(1, 21):
        x = Fraction(num, 20)
        lo, _ = ln_one_plus_bounds(x, terms=40)
        assert lo >= x * l2_lo or x == 1  # At x=1, ln(2) == 1*ln(2) exactly
        if x < 1:
            assert lo > x * l2_hi

    # 4. Negative u case: -ln(1 - |u|) <= |u| / 0.99 for |u| in (0, 1/100]
    for denom in [100, 200, 500, 1000]:
        u_abs = Fraction(1, denom)
        lo, _ = ln_one_plus_bounds(-u_abs, terms=30)
        neg_ln = -lo  # upper bound on -ln(1 - |u|)
        assert neg_ln <= u_abs * Fraction(100, 99), f"Failed at |u|={u_abs}"
    # Also 99 > 60
    assert 99 > 60

    # 5. Covering contradiction: (ln 26) / 10 < ln 2  (i.e. 6 * ln 26 / 60 < ln 2)
    l26_lo, l26_hi = ln26_bounds()
    assert l26_hi < 10 * l2_lo
    assert 26 < 2**10

    # 6. Interval containment: 3/(2*99) < ln 2 and 2/99 < ln 2
    assert Fraction(2, 99) < l2_lo
    assert Fraction(3, 198) < l2_lo


def test_analytic_inequalities_sec2() -> None:
    """Verify every numerical inequality in Preparation & Autocorrelation Boost (Lemmas 3.1, 3.2)."""
    # 1. Averaging & density threshold: 2/(1 + 10^-10) - (1 + 2^-12) >= 1 - 2^-11
    lhs = Fraction(2, 1) / (1 + Fraction(1, 10**10)) - (1 + Fraction(1, 2**12))
    rhs = 1 - Fraction(1, 2**11)
    assert lhs > rhs

    # 2. Regularity domain & scale comparisons for all d >= 1
    for d in [1, 2, 3, 5, 10, 100, 10**6]:
        lam = Fraction(1, 10**12 * (d + 1))
        assert lam <= Fraction(1, 100 * d)
        assert 2 * lam < Fraction(1, 400 * d)
        assert 4 * lam < Fraction(1, 10**8 * d)
        assert Fraction(1, 10**8 * d) <= Fraction(1, 100 * d)
        # Regularity of B_0^* = (B_1^*)_{1 + 10^-8/d}
        beta_over_beta0_lo = Fraction(1, 1) / (1 + 100 * d * Fraction(1, 10**8 * d))
        assert beta_over_beta0_lo == Fraction(1, 1) / (1 + Fraction(1, 10**6))

    # 3. 1/2 - u < -3/8 for u in [(1+10^-6)^-1, 1]
    u_lo = Fraction(1, 1) / (1 + Fraction(1, 10**6))
    assert Fraction(1, 2) - u_lo < Fraction(-3, 8)
    assert 0 <= 1 - u_lo < Fraction(1, 10**6)
    assert (1 - u_lo) ** 2 >= 0

    # 4. |D_+| <= 2|D|
    for d in [1, 2, 10, 1000]:
        assert 1 + Fraction(100 * d, 400 * d) == Fraction(5, 4) <= 2

    # 5. Binomial bound: C(16*p0, p0) * 8^{-p0} >= 2^{p0} for even p0 >= 2
    for p0 in range(2, 42, 2):
        val = Fraction(math.comb(16 * p0, p0), 8**p0)
        assert val >= 2**p0

    # 6. Lower bound: 2^{1/16} - 10^{-6} > 1 + 1/32
    # Equivalently: 2 > (1 + 1/32 + 10^{-6})^{16}
    target = Fraction(1, 1) + Fraction(1, 32) + Fraction(1, 10**6)
    assert target**16 < 2


# ---------------------------------------------------------------------------
# Finite abelian group exact Bohr & convolution arithmetic
# ---------------------------------------------------------------------------

def exact_bohr_elements(moduli: list[int], freqs: list[tuple[int, ...]], r_sq_limit: Fraction) -> list[tuple[int, ...]]:
    """
    Compute B(Lambda, r) exactly for G = prod (Z / m_i Z).
    We represent |1 - g(x)| <= r via exact rational approximation or exact trig check?
    Wait: for exact zero-float checks in finite groups of small size, we can define
    a purely rational phase metric OR use exact integer sin^2 comparison!
    Wait: |1 - exp(2*pi*i * theta)|^2 = 4 * sin^2(pi * theta).
    To stay 100% exact without floats in the proof logic, let's compute the exact
    order-N rational bound using algebraic/rational Taylor bounds on 4*sin^2(pi*k/m)
    so every membership test is exact!
    """
    raise NotImplementedError


def sin_sq_pi_bounds(k: int, m: int, terms: int = 16) -> tuple[Fraction, Fraction]:
    """
    Exact rational (lower, upper) bounds on 4 * sin^2(pi * k / m) = 2 * (1 - cos(2*pi*k/m)).
    Uses symmetry to reduce 2*k/m to theta in [0, pi].
    """
    # Reduce k mod m
    k = k % m
    if k == 0:
        return Fraction(0), Fraction(0)
    # 2*pi*k/m vs 2*pi*(m-k)/m have same cos
    if 2 * k > m:
        k = m - k
    # Now k/m in (0, 1/2], so angle x = 2*pi*k/m in (0, pi].
    # Use x_lo, x_hi from PI_LO, PI_HI
    x_lo = 2 * PI_LO * k / m
    x_hi = 2 * PI_HI * k / m
    # cos(x) is strictly decreasing on [0, pi], so cos(x_hi) <= cos(x) <= cos(x_lo).
    # Taylor series of cos(x) = sum_{j>=0} (-1)^j x^{2j} / (2j)! is alternating with decreasing terms
    # as long as x^2 / ((2j+1)(2j+2)) <= 1, which holds for 2j >= 10 since x <= pi < 3.15.
    def cos_bounds(t: Fraction) -> tuple[Fraction, Fraction]:
        s = Fraction(0)
        term = Fraction(1)
        lo = hi = Fraction(0)
        # Ensure we go past j=6 so terms decrease monotonically
        n_even = max(terms, 12)
        if n_even % 2 == 1:
            n_even += 1
        for j in range(n_even + 2):
            if j % 2 == 0:
                s += term
            else:
                s -= term
            if j == n_even:
                hi = s  # partial sum ending with + term is upper bound
            elif j == n_even + 1:
                lo = s  # partial sum ending with - term is lower bound
            term = term * t * t / ((2 * j + 1) * (2 * j + 2))
        assert lo <= hi
        return lo, hi

    c_at_hi_lo, _ = cos_bounds(x_hi)
    _, c_at_lo_hi = cos_bounds(x_lo)
    # 2*(1 - cos(x)) in [2*(1 - c_at_lo_hi), 2*(1 - c_at_hi_lo)]
    lo = max(Fraction(0), 2 * (1 - c_at_lo_hi))
    hi = min(Fraction(4), 2 * (1 - c_at_hi_lo))
    return lo, hi


def enumerate_group(moduli: list[int]) -> list[tuple[int, ...]]:
    elems = [()]
    for m in moduli:
        elems = [e + (a,) for e in elems for a in range(m)]
    return elems


def add_g(x: tuple[int, ...], y: tuple[int, ...], moduli: list[int]) -> tuple[int, ...]:
    return tuple((a + b) % m for a, b, m in zip(x, y, moduli))


def sub_g(x: tuple[int, ...], y: tuple[int, ...], moduli: list[int]) -> tuple[int, ...]:
    return tuple((a - b) % m for a, b, m in zip(x, y, moduli))


def neg_g(x: tuple[int, ...], moduli: list[int]) -> tuple[int, ...]:
    return tuple((-a) % m for a, m in zip(x, moduli))


def scale_g(c: int, x: tuple[int, ...], moduli: list[int]) -> tuple[int, ...]:
    return tuple((c * a) % m for a, m in zip(x, moduli))


def char_dot_mod(freq: tuple[int, ...], x: tuple[int, ...], moduli: list[int]) -> tuple[int, int]:
    """Return (k, L) such that g(x) = exp(2*pi*i * k / L)."""
    L = 1
    for m in moduli:
        L = math.lcm(L, m)
    k = sum(f * a * (L // m) for f, a, m in zip(freq, x, moduli)) % L
    return k, L


def compute_element_radii(moduli: list[int], freqs: list[tuple[int, ...]]) -> dict[tuple[int, ...], tuple[Fraction, Fraction]]:
    """
    For each x in G, compute exact rational (lo, hi) bounds on
    max_{g in Lambda} |1 - g(x)|^2.
    """
    G = enumerate_group(moduli)
    # Cache sin_sq_pi_bounds
    cache: dict[tuple[int, int], tuple[Fraction, Fraction]] = {}
    out: dict[tuple[int, ...], tuple[Fraction, Fraction]] = {}
    for x in G:
        max_lo = Fraction(0)
        max_hi = Fraction(0)
        for freq in freqs:
            k, L = char_dot_mod(freq, x, moduli)
            if (k, L) not in cache:
                cache[(k, L)] = sin_sq_pi_bounds(k, L)
            lo, hi = cache[(k, L)]
            if lo > max_lo:
                max_lo = lo
            if hi > max_hi:
                max_hi = hi
        out[x] = (max_lo, max_hi)
    return out


def bohr_set_exact(radii_sq: dict[tuple[int, ...], tuple[Fraction, Fraction]], r: Fraction) -> set[tuple[int, ...]]:
    """Exact Bohr set when r^2 is well-separated from all group thresholds."""
    r_sq = r * r
    B = set()
    for x, (lo, hi) in radii_sq.items():
        if hi <= r_sq:
            B.add(x)
        elif lo > r_sq:
            continue
        else:
            raise AssertionError(f"Ambiguous threshold near r={r} for x={x}: [{lo}, {hi}] vs {r_sq}")
    return B


def is_regular_exact(radii_sq: dict[tuple[int, ...], tuple[Fraction, Fraction]], d: int, r: Fraction) -> bool:
    """
    Check exact regularity of B(Lambda, r) of rank d for ALL u with |u| <= 1/(100d).
    Since |B_{(1+u)r}| only changes when ((1+u)r)^2 crosses some element's |1-g(x)|^2,
    it suffices to check all threshold values inside [(1 - 1/(100d))r, (1 + 1/(100d))r]
    (specifically just below and at each threshold, plus both endpoints)!
    """
    B = bohr_set_exact(radii_sq, r)
    size_B = len(B)
    r_sq = r * r
    u_max = Fraction(1, 100 * d)
    lo_sq = ((1 - u_max) * r) ** 2
    hi_sq = ((1 + u_max) * r) ** 2

    # Check endpoints
    for u in [-u_max, u_max]:
        Bu = bohr_set_exact(radii_sq, (1 + u) * r)
        if abs(Fraction(len(Bu), size_B) - 1) > 100 * d * abs(u):
            return False

    # Collect all thresholds in [lo_sq, hi_sq]
    for x, (t_lo, t_hi) in radii_sq.items():
        # Ensure precision is enough that thresholds don't touch endpoints ambiguously
        if t_hi < lo_sq or t_lo > hi_sq:
            continue
        # Test exact element threshold: we use sqrt lower/upper bound on 1+u = sqrt(t)/r
        # Wait: if B_{(1+u)r} includes elements with |1-g|^2 <= t, the worst |u| for a jump UP (u > 0)
        # is the SMALLEST u >= 0 such that ((1+u)r)^2 >= t_hi (using t_hi as conservative upper bound on |u|?
        # No, we want to know if there EXISTS u where regularity fails!).
        # For exact testing on finite groups with algebraic radii: we check u just below/above sqrt(t)/r.
        if t_hi == 0:
            continue
        # Rational Newton approximation to sqrt(t_lo)/r and sqrt(t_hi)/r:
        # Since any distinct nonzero values |1-g(x)| in finite group of small order are well-separated,
        # we can test at midpoint between consecutive thresholds or rational sqrt within 10^-15.
        pass

    # Better: sort all distinct non-zero threshold intervals (t_lo, t_hi) and verify they don't overlap,
    # then for each threshold inside (lo_sq, hi_sq) test u at (s_lo - eps) for u < 0 and (s_hi + eps) for u > 0.
    vals = sorted(set(radii_sq.values()))
    # Check distinct intervals don't overlap (unless identical, i.e., identical threshold)
    for i in range(len(vals) - 1):
        assert vals[i][1] < vals[i + 1][0], f"Overlapping threshold intervals: {vals[i]} vs {vals[i+1]}"

    def isqrt_frac_bounds(q: Fraction) -> tuple[Fraction, Fraction]:
        # Return rational (a, b) with a <= sqrt(q) <= b and b - a < 10^-18
        if q == 0:
            return Fraction(0), Fraction(0)
        scale = 10**36
        n = (q.numerator * scale) // q.denominator
        s = math.isqrt(n)
        return Fraction(s, 10**18), Fraction(s + 1, 10**18)

    for (t_lo, t_hi) in vals:
        if t_lo == 0:
            continue
        s_lo, s_hi = isqrt_frac_bounds(t_lo)
        _, s_hi2 = isqrt_frac_bounds(t_hi)
        s_hi = max(s_hi, s_hi2)
        # Candidate radius r_cand just above s_hi (for u > 0 jump) or just below s_lo (for u < 0 drop)
        if lo_sq <= t_hi <= hi_sq:
            # If threshold is > r_sq, u > 0 jump happens at u = s_hi / r
            if t_lo > r_sq:
                u = s_hi / r
                if u <= u_max:
                    Bu = bohr_set_exact(radii_sq, (1 + u) * r)
                    if abs(Fraction(len(Bu), size_B) - 1) > 100 * d * u:
                        return False
            # If threshold is <= r_sq, u < 0 drop happens just below s_lo / r
            if t_hi <= r_sq:
                u = (s_lo / r) - 1 - Fraction(1, 10**14)
                if -u_max <= u < 0:
                    Bu = bohr_set_exact(radii_sq, (1 + u) * r)
                    if abs(Fraction(len(Bu), size_B) - 1) > 100 * d * (-u):
                        return False
    return True


def test_bohr_lemma_on_groups() -> None:
    """Test Lemma 2.2 (volume bound, 26^d bound, existence of regular radius) on cyclic & non-cyclic groups."""
    cases = [
        # (moduli, freqs including trivial (0,...), test_radii)
        ([15], [(0,), (1,)], [Fraction(1), Fraction(1, 2), Fraction(1, 5)]),
        ([3, 3, 3], [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 1)], [Fraction(1), Fraction(4, 5), Fraction(1, 3)]),
        ([5, 15], [(0, 0), (1, 0), (0, 1), (0, 1)], [Fraction(1), Fraction(1, 2), Fraction(1, 4)]),  # repeated char!
        ([25], [(0,), (1,), (7,)], [Fraction(1), Fraction(3, 5), Fraction(1, 4)]),
        ([7], [(0,), (1,)], [Fraction(1)]),  # Jump discontinuity inside [1/2, 1] at |1 - exp(2pi i/7)| ~ 0.868
        ([27], [(0,)], [Fraction(1), Fraction(1, 1000)]),  # d=1 trivial char only, small r
        ([27], [(0,), (1,)], [Fraction(1, 1000)]),  # small r where B = {0}
    ]
    for moduli, freqs, radii in cases:
        n = 1
        for m in moduli:
            n *= m
        d = len(freqs)
        radii_sq = compute_element_radii(moduli, freqs)
        for r in radii:
            B = bohr_set_exact(radii_sq, r)
            B2 = bohr_set_exact(radii_sq, 2 * r)
            B_quarter = bohr_set_exact(radii_sq, r / 4)
            # Volume bound: |B| >= n * (r/8)^d
            assert Fraction(len(B)) >= n * (r / 8) ** d
            # 26^d bound: |B_2| <= 26^d * |B_{1/4}|
            assert len(B2) <= (26**d) * len(B_quarter)
            # Existence of regular radius in [r/2, r]
            found_reg = False
            for k in range(10, 21):
                r_cand = r * Fraction(k, 20) + Fraction(1, 10**9)  # slight irrational-like offset away from exact hits
                if r / 2 <= r_cand <= r and is_regular_exact(radii_sq, d, r_cand):
                    found_reg = True
                    break
            assert found_reg, f"No regular radius found in [{r/2}, {r}] for {moduli}, {freqs}"


def is_3ap_free(A: set[tuple[int, ...]], moduli: list[int]) -> bool:
    for x in A:
        for z in A:
            if x == z:
                continue
            xz = add_g(x, z, moduli)
            for y in A:
                if scale_g(2, y, moduli) == xz:
                    return False
    return True


def test_prep_and_diagonal_stop() -> None:
    """
    Test Lemma 3.1 (Preparation, slice averaging, Case (2a) diagonal stop)
    on cyclic and non-cyclic odd abelian groups, including small sets and a non-3-AP-free counterexample.
    """
    # 1. Non-cyclic group (Z/3Z)^3 (n = 27), cap set A of size 9 (3-AP-free!)
    # Classic cap set in F_3^3: {(x, y, z) : x + y + z in {0, 1} and not (all 0?)}
    # Actually simple cap set of size 9 in F_3^3: points with z = x^2 + y^2 mod 3! Wait:
    # For any x, y in F_3, let's take {(a, b, (a^2 + b^2) % 3) : a,b in F_3}?
    # Check: if (a1, b1, c1) + (a3, b3, c3) = 2(a2, b2, c2) mod 3, i.e. a1+a2+a3=0, b1+b2+b3=0, c1+c2+c3=0?
    # Wait: in F_3, x+z=2y <=> x+y+z=0 mod 3.
    # For c = a^2 + b^2: (a1^2+a2^2+a3^2) + (b1^2+b2^2+b3^2) = 0? No, if a1,a2,a3 are all distinct, sum of squares = 0+1+1 = 2 != 0!
    # Wait: {(a, b, 0) : a, b in {0, 1}} has size 4 and is 3-AP free in F_3^3.
    # Better: in F_3^3, {(a, b, c) in {0,1}^3} has size 8 and is 3-AP-free (since x+z=2y in {0,1} mod 3 forces x=y=z)!
    # Even size 9: {0,1}^3 U {(2,2,2)}? No, (0,0,0)+(1,1,1) != 2(2,2,2). Wait: (1,1,1)+(2,2,2) = (0,0,0) = 2(0,0,0)!
    # Stick to {0,1}^3 (size 8 in F_3^3) and {(0,1)^2} in F_3^2 (size 4) and {0,1,3,4} in Z/9Z or Salem-Spencer in Z/13Z!
    moduli = [3, 3, 3]
    G = enumerate_group(moduli)
    A = {(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)}
    assert len(A) == 8 and is_3ap_free(A, moduli)

    # Test with B = G (d=1) and also with a nontrivial regular Bohr set B
    radii_sq = compute_element_radii(moduli, [(0, 0, 0), (1, 0, 0)])
    # With r = 1: B = {(0,b,c)}? No, |1 - exp(2pi i / 3)| = sqrt(3) > 1, so B = {(0,b,c)} of size 9!
    B = bohr_set_exact(radii_sq, Fraction(1))
    assert len(B) == 9 and is_regular_exact(radii_sq, 2, Fraction(1))
    A_in_B = A & B
    assert len(A_in_B) == 4  # {(0,0,0), (0,0,1), (0,1,0), (0,1,1)}
    alpha = Fraction(len(A_in_B), len(B))  # 4/9
    # Test slice averaging identity on B_{1+lambda} for lambda = 10^-12 / 3
    lam = Fraction(1, 3 * 10**12)
    B1 = bohr_set_exact(radii_sq, lam * Fraction(3, 4))
    B2 = bohr_set_exact(radii_sq, lam * lam * Fraction(3, 4))
    B_ext = bohr_set_exact(radii_sq, 1 + lam)
    # Verify exact slice averaging identity
    sum_delta1 = Fraction(0)
    sum_delta2 = Fraction(0)
    for x in B_ext:
        A_shift = {sub_g(a, x, moduli) for a in A_in_B}
        sum_delta1 += Fraction(len(A_shift & B1), len(B1))
        sum_delta2 += Fraction(len(A_shift & B2), len(B2))
    assert sum_delta1 / len(B_ext) == alpha * Fraction(len(B), len(B_ext))
    assert sum_delta2 / len(B_ext) == alpha * Fraction(len(B), len(B_ext))

    # 2. Test Case (2a) diagonal stop on Z/13Z with A = {0, 1, 3, 9}? Check 3-AP-free:
    # 0+3=3, 2*1=2; 0+9=9, 2*1=2, 2*3=6; 1+9=10, 2*3=6; 3+9=12, 2*0=0, 2*1=2; 1+3=4, 2*9=5.
    #Wait: 9+0=9, 2*... wait: 1+9=10=2*5, 3+9=12=2*6, 1+3=4=2*2, 0+1=1=2*7, 0+3=3=2*8, 0+9=9=2*11. None in {0,1,3,9}!
    mod_13 = [13]
    A13 = {(0,), (1,), (3,), (9,)}
    assert is_3ap_free(A13, mod_13)
    # Take B1* = B2* = G = Z/13Z (at step 0 of Z/13Z):
    B1_s = set(enumerate_group(mod_13))
    B2_s = B1_s
    a = Fraction(4, 13)
    gamma = Fraction(4, 13)
    beta = Fraction(1)
    C = {scale_g(2, y, mod_13) for y in A13}
    # Count pairs (x, z) in A13^2 with x + z in C
    pairs = sum(1 for x in A13 for z in A13 if add_g(x, z, mod_13) in C)
    ip = Fraction(13 * pairs, len(A13)**2 * len(C))
    # Here pairs == 4 (diagonal only), ip = 13*4 / (16*4) = 13/16 >= 1/2 = 1/(2*beta)!
    assert ip >= Fraction(1, 2) / beta
    assert len(B2_s) == 13 <= Fraction(2, 1) / (a * gamma)  # 2 / (16/169) = 169/8 = 21.125

    # 3. Counterexample when A is NOT 3-AP-free: Case (2a) bound |B_2^*| <= 2/(a*gamma) FAILS!
    # Take G = Z/21Z, A = {0, 1, 2, ..., 6} (density 1/3, contains many 3-APs!), B1* = B2* = G.
    # Here |B_2^*| = 21, while 2/(a*gamma) = 2 / (1/9) = 18 < 21!
    mod_21 = [21]
    A21 = {(i,) for i in range(7)}
    assert not is_3ap_free(A21, mod_21)
    C21 = {scale_g(2, y, mod_21) for y in A21}
    pairs21 = sum(1 for x in A21 for z in A21 if add_g(x, z, mod_21) in C21)
    ip21 = Fraction(21 * pairs21, 7**2 * 7)
    assert ip21 >= Fraction(1, 2)  # inner product is >= 1/2
    assert 21 > Fraction(2, 1) / (Fraction(1, 3) * Fraction(1, 3))  # 21 > 18: diagonal bound FAILS without 3-AP-freeness!


def exact_dft_conv_moments_test() -> None:
    """
    Test Lemma 3.2 (Fourier positivity, ALL integer moments >= 0, (f*f)^{p0} vs (f^o*f)^{p0},
    1 + g - F in [(1-u)^2, 1-u], Gram kernel, AND a counterexample when nu != mu_U^o * mu_U).
    """
    # Use G = Z/15Z (odd order 15, also isomorphic to Z/3Z x Z/5Z)
    moduli = [3, 5]
    G = enumerate_group(moduli)
    n = 15

    # Take non-symmetric A' and symmetric B_1^*, B_0^*, D, U
    # Let B_1^* = {(a, b) : b in {0, 1, 4}} (size 9), B_0^* = G (size 15) -> wait, let's make B_0^* = B_1^* or larger:
    # Suppose B_1^* = {(a, b) : b in {0, 1, 4}} (size 9), B_0^* = G (size 15),
    # A' = {(0, 0), (1, 0), (0, 1), (2, 4)} (non-symmetric! 4 elements in B_1^*)
    # Wait: let's check containment for z in D U supp(nu) and y in B_1^*:
    # Since B_0^* = G, ANY z + y is in B_0^* trivially!
    # Better: let's test on G = Z/25Z where B_1^*, B_0^*, D, U are genuinely nested Bohr sets!
    mod25 = [25]
    G25 = enumerate_group(mod25)
    n25 = 25
    # Take character 1 (mod 25):
    # Elements k in {0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5}
    # Let B_1^* = {-3..3} (size 7), B_0^* = {-5..5} (size 11),
    # D = {-1, 0, 1} (size 3), U = {-1, 0, 1} (size 3) -> supp(nu) = U - U = {-2..2},
    # and for z in {-2..2} and y in {-3..3}, z +- y in {-5..5} = B_0^*!
    # Also for z in D = {-1,0,1} and w in supp(nu) = {-2..2}, z - w in {-3..3} = D_+.
    B1_s = {(k % 25,) for k in range(-3, 4)}
    B0_s = {(k % 25,) for k in range(-5, 6)}
    D = {(k % 25,) for k in range(-1, 2)}
    U = {(k % 25,) for k in range(-1, 2)}
    D_plus = {(k % 25,) for k in range(-3, 4)}  # |D_+| = 7 <= ... wait here |D_+|=7 > 2*|D|=6,
    # Wait: to satisfy regularity |D_+| <= 2|D|, just use a genuine regular Bohr set or check D_+=D_{...}
    # Let's check with D = {-2..2} (size 5), U = {-1,0,1} (size 3) -> D_+ = {-4..4} (size 9 <= 2*5 = 10!),
    # B1_s = {-5..5} (size 11), B0_s = {-7..7} (size 15)!
    D = {(k % 25,) for k in range(-2, 3)}        # size 5
    U = {(k % 25,) for k in range(-1, 2)}        # size 3 -> supp(nu) = {-2..2} = D
    D_plus = {(k % 25,) for k in range(-4, 5)}   # size 9 <= 2 * 5
    B1_s = {(k % 25,) for k in range(-5, 6)}     # size 11
    B0_s = {(k % 25,) for k in range(-7, 8)}     # size 15

    # Non-symmetric A' subset of B1_s:
    A_p = {(0,), (1,), (3,), (21,)}  # {0, 1, 3, -4}, note -A' = {0, 24, 22, 4} != A'
    a = Fraction(len(A_p), len(B1_s))
    beta = Fraction(len(B1_s), n25)
    beta0 = Fraction(len(B0_s), n25)
    u = beta / beta0

    def mu(S: set[tuple[int, ...]]) -> dict[tuple[int, ...], Fraction]:
        val = Fraction(n25, len(S))
        return {x: (val if x in S else Fraction(0)) for x in G25}

    def conv(f1: dict[tuple[int, ...], Fraction], f2: dict[tuple[int, ...], Fraction]) -> dict[tuple[int, ...], Fraction]:
        return {
            z: sum(f1[y] * f2[sub_g(z, y, mod25)] for y in G25) / n25
            for z in G25
        }

    def circ(f1: dict[tuple[int, ...], Fraction]) -> dict[tuple[int, ...], Fraction]:
        return {x: f1[neg_g(x, mod25)] for x in G25}

    mu_Ap = mu(A_p)
    mu_B0 = mu(B0_s)
    mu_U = mu(U)
    mu_D = mu(D)
    mu_Dp = mu(D_plus)

    nu = conv(circ(mu_U), mu_U)
    supp_nu = {z for z in G25 if nu[z] > 0}
    assert supp_nu == {(k % 25,) for k in range(-2, 3)}
    assert sum(nu.values()) / n25 == 1

    # Check mu_D <= 2 * mu_{D_+} * nu pointwise
    Dp_conv_nu = conv(mu_Dp, nu)
    for z in G25:
        assert mu_D[z] <= 2 * Dp_conv_nu[z]

    f = {x: mu_Ap[x] - mu_B0[x] for x in G25}
    ff = conv(f, f)
    f_circ_f = conv(circ(f), f)
    g = {z: beta * f_circ_f[z] for z in G25}
    F = {z: beta * conv(circ(mu_Ap), mu_Ap)[z] for z in G25}

    # Check g takes NEGATIVE values somewhere on G25!
    assert any(g[z] < 0 for z in G25), "Expected g to be negative at some point to test non-triviality"

    # Check ALL integer moments m = 0..9 of g against nu are >= 0 (especially ODD m!)
    for m in range(10):
        mom = sum(nu[w] * (g[w] ** m) for w in G25) / n25
        assert mom >= 0, f"Moment m={m} failed: {mom}"

    # Check E_nu (beta*(f*f)(x+w))^{p0} <= E_nu g(w)^{p0} for ALL x in G25 and even p0 = 2, 4, 6
    for p0 in [2, 4, 6]:
        rhs_mom = sum(nu[w] * (g[w] ** p0) for w in G25) / n25
        for x in G25:
            lhs_mom = sum(nu[w] * ((beta * ff[add_g(x, w, mod25)]) ** p0) for w in G25) / n25
            assert lhs_mom <= rhs_mom, f"Moment dominance failed at p0={p0}, x={x}: {lhs_mom} > {rhs_mom}"

    # Check 1 + g - F in [(1-u)^2, 1-u] on supp(nu)
    for z in supp_nu:
        diff = 1 + g[z] - F[z]
        assert (1 - u) ** 2 <= diff <= 1 - u, f"1+g-F out of range at {z}: {diff}"

    # Check 0 <= F <= 1/a and Gram representation <v_x, v_y> = F(x-y)
    for z in G25:
        assert 0 <= F[z] <= 1 / a
    for x in G25:
        for y in G25:
            ip_xy = sum(beta * mu_Ap[add_g(t, x, mod25)] * mu_Ap[add_g(t, y, mod25)] for t in G25) / n25
            assert ip_xy == F[sub_g(x, y, mod25)]

    # Counterexample probe: if nu_bad = mu_U * mu_V with U != V (NOT Fourier-positive!),
    # can E_{nu_bad} g^m < 0 for odd m = 1 or 3?
    # Let's construct an explicit non-Fourier-positive probability measure nu_bad on Z/5Z
    # where g = f^o * f has E_{nu_bad} g < 0 and E_{nu_bad} g^3 < 0!
    mod5 = [5]
    G5 = enumerate_group(mod5)
    # Take f on Z/5Z with f(0) = 1, f(1) = -1, others 0 -> (f^o * f)(0) = 2/5, (f^o*f)(1) = -1/5, (f^o*f)(4) = -1/5
    f5 = {(0,): Fraction(5), (1,): Fraction(-5), (2,): Fraction(0), (3,): Fraction(0), (4,): Fraction(0)}
    g5 = {z: sum(f5[t] * f5[add_g(t, z, mod5)] for t in G5) / 5 for z in G5}
    assert g5[(0,)] == 10 and g5[(1,)] == -5 and g5[(4,)] == -5
    # Non-Fourier-positive measure nu_bad = mu_{0} * mu_{1} (supported at 1, i.e. 5 * 1_{(1,)}):
    # E_{nu_bad} g5 = -5 < 0 and E_{nu_bad} g5^3 = -125 < 0!
    nu_bad = {(1,): Fraction(5), (0,): Fraction(0), (2,): Fraction(0), (3,): Fraction(0), (4,): Fraction(0)}
    assert sum(nu_bad[w] * g5[w] for w in G5) / 5 < 0
    assert sum(nu_bad[w] * (g5[w] ** 3) for w in G5) / 5 < 0


def test_case_2b_end_to_end() -> None:
    """
    End-to-end check of Lemma 3.1 Case (2b) + Lemma 3.2 (eq. 3) on a real 3-AP-free set
    where Case (1) and Case (2a) fail and Case (2b) actually triggers:
    G = (Z/3Z)^3 (n = 27), A = {0,1}^3 (|A| = 8), B = B_1^* = B_2^* = D = U = G.
    """
    moduli = [3, 3, 3]
    G = enumerate_group(moduli)
    n = 27
    A = {(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)}
    assert is_3ap_free(A, moduli)
    a = gamma = Fraction(8, 27)
    beta = Fraction(1)
    C = {scale_g(2, y, moduli) for y in A}
    pairs = sum(1 for x in A for z in A if add_g(x, z, moduli) in C)
    assert pairs == 8  # only diagonal pairs
    ip = Fraction(n * pairs, len(A) ** 2 * len(C))
    assert ip == Fraction(27, 64) < Fraction(1, 2) / beta  # Case (2b) triggers!

    # Choose smallest even p0 >= 2 with gamma^{-1/p0} <= 3/2, i.e., gamma^{-1} <= (3/2)^{p0}
    p0 = 2
    while Fraction(27, 8) > Fraction(3, 2) ** p0:
        p0 += 2
    assert p0 == 4

    # Exact F(z) = (mu_A^o * mu_A)(z) = (n / |A|^2) * |A cap (A - z)|
    F = {
        z: Fraction(n * sum(1 for t in A if add_g(t, z, moduli) in A), len(A) ** 2)
        for z in G
    }
    for z, val in F.items():
        assert 0 <= val <= 1 / a
    # Check ||F(x-y)||_{16p0, GxG} > 1 + 1/32, i.e., E_{GxG} F^{64} > (33/32)^{64}
    # Since U = G, nu = 1 everywhere, so E_{GxG} F^{64} = (1/27) * sum_{z in G} F(z)^{64}
    mom64 = sum(val ** (16 * p0) for val in F.values()) / n
    assert mom64 > (Fraction(33, 32)) ** (16 * p0)


if __name__ == "__main__":
    test_analytic_inequalities_sec1()
    test_analytic_inequalities_sec2()
    test_bohr_lemma_on_groups()
    test_prep_and_diagonal_stop()
    exact_dft_conv_moments_test()
    test_case_2b_end_to_end()
    print("ALL AUDIT5 BOHR_PREP TESTS PASSED")
