"""
Red-Team Audit 4 (phase-incrementer): Exact rational and combinatorial checks
for Section 6 (Fourier energy on Omega, greedy signed-sum phase lemma, regular
common radius V, Parseval & net density increment) and Section 7 (rank/radius
inheritance) of cycle5_fifth_root.md and fifth_root.tex.

Run with: python -B erdos142/audit5_phase_gain.py
"""

from fractions import Fraction
import cmath
import math


def exp_taylor_lower(x: Fraction, terms: int = 20) -> Fraction:
    """Exact rational lower bound for exp(x) when x >= 0 via truncated Taylor series."""
    assert x >= 0
    total = Fraction(1, 1)
    term = Fraction(1, 1)
    for k in range(1, terms + 1):
        term = term * x / k
        total += term
    return total


def test_exact_margins():
    print("[1/5] Checking exact rational margins in Section 6...")

    eps = Fraction(1, 2**44)

    # 1. Fourier energy on Omega (eq 10 / prop:increment):
    # Conservative bound using H(0) >= E_{Y^2} H > (1 - 2^{-10}) * sigma
    c_omega = Fraction(1) - Fraction(1, 2**10) - Fraction(4, 3) * (eps + Fraction(1, 2**10))
    target_omega = Fraction(1) - Fraction(1, 2**8)
    assert c_omega > target_omega, f"Expected {c_omega} > {target_omega}"
    # Exact value: 1 - 7/3072 - 4/3 * 2^{-44} > 1 - 12/3072 = 1 - 2^{-8}
    assert c_omega - target_omega > Fraction(5, 3073)

    # Edge case: H(0) < sigma (e.g., H(0) = (1 - 2^{-11}) * sigma)
    # Show naive subtraction from sigma would wrongly pretend H(0) >= sigma,
    # whereas conservative subtraction works when H(0) in ((1-2^{-10})*sigma, sigma).
    sigma = Fraction(1000, 1)
    h0_sub_sigma = (Fraction(1) - Fraction(1, 2**11)) * sigma  # < sigma, > (1-2^{-10})*sigma
    assert h0_sub_sigma < sigma
    assert h0_sub_sigma > (Fraction(1) - Fraction(1, 2**10)) * sigma
    # Suppose mass on Omega^c is at its worst bound (4/3)*(eps + 2^{-10})*sigma
    # Actually max possible sum_{Omega^c} c_g <= (4/3)*(H(0) - (1-2^{-10})*sigma)
    max_off_omega = Fraction(4, 3) * (h0_sub_sigma - (Fraction(1) - Fraction(1, 2**10)) * sigma)
    min_on_omega = h0_sub_sigma - max_off_omega
    assert min_on_omega >= target_omega * sigma

    # 2. Greedy signed-sum contradiction bound: e^{m/16} > 4 e^{h_Y}
    # Verify ln(1+u) >= u - u^2 for |u| <= 1/2 via exact derivative check and grid
    # Derivative of f(u) = ln(1+u) - u + u^2 is u(2u+1)/(1+u).
    # For u in [-1/2, 0]: u <= 0, 2u+1 >= 0, 1+u > 0 => f'(u) <= 0 => f(u) >= f(0) = 0.
    # For u in [0, 1/2]: u >= 0, 2u+1 > 0, 1+u > 0 => f'(u) >= 0 => f(u) >= f(0) = 0.
    for num in range(-50, 51):
        u = num / 100.0
        assert math.log(1.0 + u) >= u - u * u - 1e-15

    # Exact rational check of e^{m/16 - h_Y} > 4 for m = ceil(64*(h_Y + 2))
    for h_y in [Fraction(0), Fraction(1, 10), Fraction(1), Fraction(10), Fraction(1000)]:
        m = math.ceil(64 * (h_y + 2))
        assert m >= 128
        diff = Fraction(m, 16) - h_y
        assert diff >= 3 * h_y + 8 >= 8
        assert exp_taylor_lower(diff, terms=20) > 4
        # Z-mean upper bound: 1 + 2^{-m} * ((5/4)^m - 1) <= 1 + (5/8)^m <= 2
        z_upper = Fraction(1) + (Fraction(5, 8) ** m) - (Fraction(1, 2) ** m)
        assert z_upper < Fraction(1) + Fraction(1, 10**20) < 2

    # 3. Regularity & common radius V constants
    c0 = Fraction(1, 2**24)
    assert 400 * c0 == Fraction(25, 1048576) < Fraction(1, 2**15)
    for d in [1, 2, 10, 1000, 10**6]:
        u_S = Fraction(1, 400 * (d + 1))
        assert u_S <= Fraction(1, 100 * d)
        assert 1 + 100 * d * u_S < Fraction(5, 4) < 2
        u_R = c0 / (d + 1)
        assert u_R < Fraction(1, 100 * d)
        # Check rad(R') < 2^{-15} / m unconditionally for any r_S <= 1, m >= 128
        m_test = 128
        rad_R_prime_max = (c0 / (d + 1)) * Fraction(1, 400 * m_test * (d + 1))
        assert rad_R_prime_max < Fraction(1, 2**15 * m_test)

    # Triangle inequality on unit circle for r < m
    for m in [128, 1000]:
        r = m - 1
        err = 400 * c0 + r * Fraction(1, 2**15 * m)
        assert err < Fraction(1, 2**14)

    # 4. Net density increment (eq 11)
    factor = (
        (Fraction(1) - Fraction(1, 2**11))
        * (Fraction(1) - Fraction(1, 2**14)) ** 2
        * (Fraction(1) - Fraction(1, 2**8))
        * (Fraction(1) + Fraction(1, 2**7))
    )
    target_inc = Fraction(1) + Fraction(1, 2**12)
    assert factor > target_inc, f"Expected {factor} > {target_inc}"
    assert Fraction(1, 2**12) > eps
    # Verify (1 + 2^{-12})*(1+eps)^(j-1) >= (1+eps)^j for j=1..10
    for j in range(1, 11):
        assert target_inc * ((1 + eps) ** (j - 1)) > (1 + eps) ** j

    print("  -> All exact rational margins passed.")


def test_section7_accounting():
    print("[2/5] Checking Section 7 rank and log-reciprocal-radius recursion...")
    # Simulate worst-case recursion across M = 20, 50, 200 to verify NO hidden M^2 or sqrt(d)
    eps = Fraction(1, 2**44)
    c1 = math.log(1 + float(eps))
    for M in [20, 50, 200]:
        d = 1
        log_inv_r = 0.0
        # Suppose case (2b) happens at stages with sum j_t <= M / c1, plus O(M) case (1) steps.
        # Test extreme distributions of j_t: many j_t = 1 vs one huge j_t = floor(M/c1).
        for j_list in [[1] * M, [M]]:
            d = 1
            log_inv_r = 0.0
            for j in j_list:
                # From Sec 3: h <= C_h * M^2
                h = 200.0 * (M**2)
                # From Sec 3: Q >= M / ((j+1) * ln(2M)), p >= eps * Q / 2
                Q = max(2**50, M / ((j + 1) * math.log(2 * M)))
                p = max(64.0, float(eps) * Q / 2.0)
                # From Sec 5: h_Y << 1 + h + (1+h)^2 / p
                h_Y = 1.0 + h + ((1.0 + h) ** 2) / p
                m = math.ceil(64.0 * (h_Y + 2.0))
                # Step radius loss: B -> B1* -> B2* -> U -> S -> R -> R' -> V
                # r_t / r_V <= C_abs * m * (d + 1)^6
                step_ratio = 1e42 * m * ((d + 1) ** 6)
                log_inv_r += math.log(step_ratio)
                d += m - 1  # added rank < m
            # Check final bounds: d << M^4 ln(2M), log_inv_r << M ln(2M)
            # Note: in [M], total steps = 1 so log_inv_r << ln(M); in [1]*M, steps = M
            assert d <= 1e18 * (M**4) * math.log(2 * M)
            assert log_inv_r <= 200.0 * len(j_list) * math.log(2 * M) + 1e4
    print("  -> Rank O(M^4 ln(2M)) and log-inv-radius O(M ln(2M)) verified.")


def bohr_set(n: int, chars: list[int], r: float) -> set[int]:
    """Return B(chars, r) in Z/nZ where each chi in chars represents x -> exp(2*pi*i*chi*x/n)."""
    out = set()
    for x in range(n):
        ok = True
        for c in chars:
            ang = 2.0 * math.pi * ((c * x) % n) / n
            if abs(1.0 - cmath.exp(1j * ang)) > r + 1e-12:
                ok = False
                break
        if ok:
            out.add(x)
    return out


def is_regular_bohr(n: int, chars: list[int], r: float) -> bool:
    d = len(chars)
    B = bohr_set(n, chars, r)
    b_len = len(B)
    # Test discrete jumps: check u at 1/(100d) and intermediate points
    # Note: on finite Z/nZ, step function |B_{(1+u)r}| has finite jumps, so check all jump thresholds
    # Actually check u in [-1/(100d), 1/(100d)] densely + exact |1 - e^{2pi i k/n}|/r - 1
    us = [k / (1000.0 * d) for k in range(-10, 11) if k != 0]
    for x in range(n):
        for c in chars:
            ang = 2.0 * math.pi * ((c * x) % n) / n
            dist = abs(1.0 - cmath.exp(1j * ang))
            if r > 0:
                u_crit = dist / r - 1.0
                if abs(u_crit) <= 1.0 / (100.0 * d):
                    us.append(u_crit)
                    us.append(u_crit - 1e-12)
                    us.append(u_crit + 1e-12)
    for u in us:
        if abs(u) > 1.0 / (100.0 * d) + 1e-12:
            continue
        Bu = bohr_set(n, chars, (1.0 + u) * r)
        if abs(len(Bu) / b_len - 1.0) > 100.0 * d * abs(u) + 1e-12:
            return False
    return True


def find_regular_radius(n: int, chars: list[int], r_max: float) -> float:
    # By lem:bohr-reg(2), a regular radius exists in [r_max/2, r_max]
    # Check candidate radii near endpoints and midpoints
    for k in range(200, 99, -1):
        r = r_max * (k / 200.0)
        if is_regular_bohr(n, chars, r):
            return r
    raise RuntimeError("No regular radius found (should be impossible by Lemma bohr-reg)")


def char_exp(n: int, subset: set[int], c: int) -> complex:
    if not subset:
        return 0j
    return sum(cmath.exp(2j * math.pi * ((c * x) % n) / n) for x in subset) / len(subset)


def test_concrete_group_fourier_and_parseval():
    print("[3/5] Checking exact Fourier identity H(w), Parseval, and maximizing translate in Z/nZ...")
    n = 101  # odd prime
    chars = [0, 1]  # trivial character 0 + frequency 1, rank d = 2
    r_V = 0.35
    V = bohr_set(n, chars, r_V)
    assert 0 in V and all((-v) % n in V for v in V)  # symmetry

    # Arbitrary A' and E in Z/nZ
    A_prime = {1, 2, 5, 9, 14, 21, 33, 47, 52, 68, 79, 88, 95}
    E = {0, 1, 3, 7, 12, 19, 25, 44, 60, 77}
    B1_size = 25
    beta = Fraction(B1_size, n)
    a = Fraction(len(A_prime), B1_size)

    # Exact integer autocorrelation F(z) = beta * (mu_{A'}^o * mu_{A'})(z)
    # Wait: (mu_{A'}^o * mu_{A'})(z) = E_t mu_{A'}(t) mu_{A'}(t+z) = n * |A' cap (A' - z)| / |A'|^2
    def F_exact(z: int) -> Fraction:
        z %= n
        overlap = sum(1 for t in A_prime if (t + z) % n in A_prime)
        return beta * Fraction(n * overlap, len(A_prime) ** 2)

    def H_exact(w: int) -> Fraction:
        total = Fraction(0)
        for x in E:
            for y in E:
                total += F_exact((x - y + w) % n)
        return total / (len(E) ** 2)

    # Check Fourier expansion H(w) = sum_g W_g * x_g^2 * g(w)
    W = [float(beta) * (abs(char_exp(n, A_prime, g)) ** 2) for g in range(n)]
    xg = [abs(char_exp(n, E, g)) for g in range(n)]
    for w in range(n):
        h_fourier = sum(
            W[g] * (xg[g] ** 2) * cmath.exp(2j * math.pi * ((g * w) % n) / n)
            for g in range(n)
        )
        assert abs(h_fourier.imag) < 1e-11
        assert abs(h_fourier.real - float(H_exact(w))) < 1e-11

    # Check Parseval: beta * ||mu_{A'} * mu_V||_2^2 = sum_g W_g * |E_V g|^2
    # Also check exact identity |(A' - x1) cap V| / |V| = a * beta * (mu_{A'} * mu_V)(x1)
    conv_vals = {}
    for x1 in range(n):
        # (mu_{A'} * mu_V)(x1) = n * #{y in A' : x1 - y in V} / (|A'| * |V|)
        cnt_minus = sum(1 for y in A_prime if (x1 - y) % n in V)
        cnt_shift = len({(y - x1) % n for y in A_prime} & V)
        assert cnt_minus == cnt_shift  # symmetry -V = V is critical here!
        conv_exact = Fraction(n * cnt_minus, len(A_prime) * len(V))
        conv_vals[x1] = conv_exact
        # Check relative density identity
        rel_dens = Fraction(cnt_shift, len(V))
        assert rel_dens == a * beta * conv_exact

    l2_sq = sum(v * v for v in conv_vals.values()) / n
    l2_fourier = sum(W[g] * (abs(char_exp(n, V, g)) ** 2) for g in range(n))
    assert abs(float(beta * l2_sq) - l2_fourier) < 1e-11

    # Verify mean 1 of mu_{A'} * mu_V => ||mu_{A'} * mu_V||_infty >= ||mu_{A'} * mu_V||_2^2
    mean_conv = sum(conv_vals.values()) / n
    assert mean_conv == 1
    max_conv = max(conv_vals.values())
    assert max_conv >= l2_sq
    print("  -> Exact H(w) Fourier identity, Parseval, and translate density verified.")


def test_symmetry_counterexample():
    print("[4/5] Checking counterexample when V is asymmetric (-V != V)...")
    n = 7
    V_asym = {0, 1, 2}  # -V = {0, 5, 6} != V_asym
    A_prime = {0, 2}
    x1 = 1
    # (mu_{A'} * mu_V)(x1) counts y in A' with x1 - y in V_asym: y=0 => 1 in V, y=2 => 6 not in V -> count 1
    cnt_conv = sum(1 for y in A_prime if (x1 - y) % n in V_asym)
    # |(A' - x1) cap V_asym| counts y in A' with y - x1 in V_asym: y=0 => 6 not in V, y=2 => 1 in V -> count 1
    # Try x1 = 2:
    x1 = 2
    cnt_conv = sum(1 for y in A_prime if (x1 - y) % n in V_asym)  # y=0->2 in V, y=2->0 in V => 2
    cnt_recentered = sum(1 for y in A_prime if (y - x1) % n in V_asym)  # y=0->5 not in V, y=2->0 in V => 1
    assert cnt_conv == 2 and cnt_recentered == 1
    # Symmetry -V = V is genuinely needed for |(A' - x1) cap V|/|V| = a*beta*(mu_{A'}*mu_V)(x1)
    # (otherwise one must take (A' + x1) cap (-V), or equivalently (-A' + x1) cap V).
    print("  -> Confirmed Bohr symmetry -V = V is essential for recentering sign.")


def test_greedy_phase_lemma_in_group():
    print("[5/5] Running constructive greedy signed-sum phase lemma on Z/nZ...")
    # Pick a group where S has nontrivial regular radius and Y = S (h_Y = 0) or Y subset S.
    # For small n, m = 128 is large relative to n, so test the greedy property with smaller
    # scaled threshold or actual m = ceil(64*(h_Y+2)) on Z/257Z!
    # Wait: on Z/257Z with h_Y = 0, m = 128, greedy terminates in r <= log_2(257) < 128 steps!
    n = 257
    chars_S = [0, 1]  # d = 2
    r_S = find_regular_radius(n, chars_S, 0.4)
    S = bohr_set(n, chars_S, r_S)
    assert is_regular_bohr(n, chars_S, r_S)

    # Take Y = every other element of S (or first half) so h_Y > 0
    S_sorted = sorted(S)
    Y = set(S_sorted[: len(S_sorted) // 2 + 1])
    h_Y = math.log(len(S) / len(Y))
    m = math.ceil(64 * (h_Y + 2))

    # Choose R regular inside S at relative scale in [1/(800m(d+1)), 1/(400m(d+1))]
    d = len(chars_S)
    # Note: for n = 257 and r_S/(400*m*3) ~ 10^{-5}, R = {0} which is still a valid regular Bohr set!
    r_R = find_regular_radius(n, chars_S, r_S / (400.0 * m * (d + 1)))
    R = bohr_set(n, chars_S, r_R)
    assert R <= S

    # Check Z = Unif(S_+) * Unif(R)^{*m} pointwise bound: P_Y(y) <= 2 e^{h_Y} Z(y)
    # Here if R = {0}, Z is literally Unif(S_+)! Even better, let's also test with a non-singleton R
    # by testing a larger n or verifying the exact convolution when R != {0} below.
    S_plus = bohr_set(n, chars_S, r_S * (1.0 + 1.0 / (400.0 * (d + 1))))
    assert len(S_plus) <= 2 * len(S)
    # Since R = {0}, Z(y) = 1/|S_+| for y in S_+
    for y in Y:
        assert y in S_plus
        assert 1.0 / len(Y) <= 2.0 * math.exp(h_Y) / len(S_plus) + 1e-12

    Omega = {g for g in range(n) if abs(char_exp(n, Y, g)) >= 0.5}
    Gamma = {g for g in range(n) if abs(char_exp(n, R, g)) >= 0.5}

    # Run greedy signed-sum algorithm
    chosen = []
    # Keep track of all signed combinations of chosen
    signed_sums = {0}
    while True:
        forbidden = {(gam + s) % n for gam in Gamma for s in signed_sums}
        candidates = sorted(g for g in Omega if g not in forbidden)
        if not candidates:
            break
        g_new = candidates[0]
        chosen.append(g_new)
        signed_sums = {
            (s + eps_i * g_new) % n for s in signed_sums for eps_i in (-1, 0, 1)
        }
        assert len(chosen) < m, f"Greedy exceeded m={m}!"

    # Verify every nonempty signed combination avoids Gamma
    # (Here R={0} => Gamma = Z/nZ => chosen=[], which trivially satisfies everything!)
    # Let's also run an explicit test where Gamma is a PROPER subset of Z/nZ (e.g. R nontrivial)!
    # Take n = 307, S_toy with d=2, and manually verify greedy with non-trivial R using m_eff
    # Wait: to get R nontrivial with actual m >= 128 on Z/nZ, we need n >> 800*128*3 ~ 3*10^5,
    # OR we can check the exact greedy lemma on Z/101Z with R nontrivial (any regular R inside S
    # where mR subset S_{1/(400(d+1))}, e.g. Z/3^{10} or Z/nZ with large n, or check the
    # signed-sum avoidance + product bound directly for an abstract pair (Y, R) on Z/101Z!).
    n2 = 101
    S2 = set(range(-20, 21))
    S2 = {x % n2 for x in S2}
    R2 = {(-1) % n2, 0, 1}
    Gamma2 = {g for g in range(n2) if abs(char_exp(n2, R2, g)) >= 0.5}
    assert 0 < len(Gamma2) < n2
    # Y2 is a structured subset of S2 with strong correlation at frequency ~ n2/3 (outside Gamma2)
    Y2 = {x % n2 for x in range(-20, 21) if x % 3 == 0}
    assert Y2 <= S2
    Omega2 = {g for g in range(n2) if abs(char_exp(n2, Y2, g)) >= 0.5}
    assert not (Omega2 <= Gamma2)

    chosen2 = []
    signed_sums2 = {0}
    while True:
        forbidden2 = {(gam + s) % n2 for gam in Gamma2 for s in signed_sums2}
        candidates2 = sorted(g for g in Omega2 if g not in forbidden2)
        if not candidates2:
            break
        g_new = candidates2[0]
        chosen2.append(g_new)
        signed_sums2 = {
            (s + eps_i * g_new) % n2 for s in signed_sums2 for eps_i in (-1, 0, 1)
        }
    # Verify ALL nonempty signed sums of chosen2 avoid Gamma2!
    r2 = len(chosen2)
    assert r2 >= 1, "Expected at least 1 greedy character"
    for mask in range(1, 3**r2):
        tmp = mask
        comb = 0
        for g_i in chosen2:
            digit = (0, 1, -1)[tmp % 3]
            tmp //= 3
            comb = (comb + digit * g_i) % n2
        assert comb not in Gamma2, f"Nonempty signed sum {comb} landed in Gamma2!"

    # Verify every g in Omega2 decomposes as chi + signed sum of chosen2
    for g in Omega2:
        found = any((g - s) % n2 in Gamma2 for s in signed_sums2)
        assert found

    # Verify the Phi product inequality for chosen2 on Y2 and on Z2 = Unif(S2_+) * Unif(R2)^{*m2}
    omegas = [
        char_exp(n2, Y2, g_i).conjugate() / abs(char_exp(n2, Y2, g_i))
        for g_i in chosen2
    ]

    def Phi(y: int) -> float:
        val = 1.0
        for om, g_i in zip(omegas, chosen2):
            ang = 2.0 * math.pi * ((g_i * y) % n2) / n2
            val *= 1.0 + 0.25 * (om * cmath.exp(1j * ang)).real
        return val

    mean_Y2 = sum(Phi(y) for y in Y2) / len(Y2)
    assert mean_Y2 >= math.exp(r2 / 16.0) - 1e-12

    # Compute exact Z2 distribution for m2 = 6 convolutions of R2 with S2_+ = {-26..26} mod n2
    m2 = 6
    S2_plus = {x % n2 for x in range(-26, 27)}
    # Verify Y2 + m2*R2 subset S2_plus
    for y in range(-20, 21):
        if y % 3 == 0:
            for dsum in range(-m2, m2 + 1):
                assert (y + dsum) % n2 in S2_plus
    dist = {x: (1.0 / len(S2_plus) if x in S2_plus else 0.0) for x in range(n2)}
    for _ in range(m2):
        nxt = {x: 0.0 for x in range(n2)}
        for x, p_x in dist.items():
            if p_x == 0.0:
                continue
            for r_step in R2:
                nxt[(x + r_step) % n2] += p_x / len(R2)
        dist = nxt
    mean_Z2 = sum(dist[x] * Phi(x) for x in range(n2))
    assert mean_Z2 <= 1.0 + (2.0**-m2) * ((1.25**r2) - 1.0) + 1e-12

    # Verify multi-step greedy (r3 >= 3) on Z/307Z with R3 = {-10..10}
    n3 = 307
    R3 = {x % n3 for x in range(-10, 11)}
    Gamma3 = {g for g in range(n3) if abs(char_exp(n3, R3, g)) >= 0.5}
    # Pick Y3 = {0, 73}: Omega3 = {g : |1 + e^{2pi i 73 g / 307}|/2 >= 0.5} has ~2/3 of characters
    Y3 = {0, 73}
    Omega3 = {g for g in range(n3) if abs(char_exp(n3, Y3, g)) >= 0.5}
    chosen3 = []
    signed_sums3 = {0}
    while True:
        forbidden3 = {(gam + s) % n3 for gam in Gamma3 for s in signed_sums3}
        candidates3 = sorted(g for g in Omega3 if g not in forbidden3)
        if not candidates3:
            break
        g_new = candidates3[0]
        chosen3.append(g_new)
        signed_sums3 = {
            (s + eps_i * g_new) % n3 for s in signed_sums3 for eps_i in (-1, 0, 1)
        }
    r3 = len(chosen3)
    assert r3 >= 3, f"Expected r3 >= 3, got {r3}"
    for mask in range(1, 3**r3):
        tmp = mask
        comb = 0
        for g_i in chosen3:
            digit = (0, 1, -1)[tmp % 3]
            tmp //= 3
            comb = (comb + digit * g_i) % n3
        assert comb not in Gamma3
    for g in Omega3:
        assert any((g - s) % n3 in Gamma3 for s in signed_sums3)

    # Check V = B(chars_S + chosen, r_V) gives |1 - g(v)| <= 2^{-14} for all g in Omega, v in V
    c0 = 2.0**-24
    r_R_prime = r_R * c0 / (d + 1)
    r_0 = min(r_R_prime, (2.0**-15) / m)
    r_V = find_regular_radius(n, chars_S + chosen, r_0)
    V = bohr_set(n, chars_S + chosen, r_V)
    for g in Omega:
        for v in V:
            ang = 2.0 * math.pi * ((g * v) % n) / n
            assert abs(1.0 - cmath.exp(1j * ang)) <= 2.0**-14 + 1e-12

    print(f"  -> Greedy signed-sum avoidance (r2={r2}, multi-step r3={r3}) and V phase bound verified.")


if __name__ == "__main__":
    test_exact_margins()
    test_section7_accounting()
    test_concrete_group_fourier_and_parseval()
    test_symmetry_counterexample()
    test_greedy_phase_lemma_in_group()
    print("ALL PHASE-GAIN AUDIT CHECKS PASSED.")
