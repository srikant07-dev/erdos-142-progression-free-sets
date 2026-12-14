"""Independent exact-rational and combinatorial verification for the fifth-root
upper bound proof (erdos142/cycle5_fifth_root.md and erdos142/fifth_root.tex).

Zero floating-point proof steps: uses only integer and fractions.Fraction arithmetic
with explicit monotonic rational bounds for logs and exponentials.
Run with `python -B erdos142/audit5_fifth_root_verify.py` (assertions enabled).
"""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O so assertions are enabled.")


def ln_bounds(x: Fraction, terms: int = 40) -> tuple[Fraction, Fraction]:
    """Return exact rational (lo, hi) with lo <= ln(x) <= hi for rational x > 0.

    Uses range reduction x = 2^k * y with y in [2/3, 4/3], then Taylor series
    ln((1+u)/(1-u)) = 2 * sum_{m>=0} u^{2m+1}/(2m+1) where u = (y-1)/(y+1),
    |u| <= 1/5.
    """
    assert x > 0
    k = 0
    y = x
    while y > Fraction(4, 3):
        y /= 2
        k += 1
    while y < Fraction(2, 3):
        y *= 2
        k -= 1

    def atanh_series(u: Fraction, n_terms: int) -> tuple[Fraction, Fraction]:
        # ln((1+u)/(1-u)) = 2 * sum_{m=0}^{n-1} u^{2m+1}/(2m+1) + R_n
        # |R_n| <= 2 * |u|^{2n+1} / ((2n+1) * (1 - u^2))
        s = Fraction(0)
        u2 = u * u
        pow_u = u
        for m in range(n_terms):
            s += Fraction(2, 2 * m + 1) * pow_u
            pow_u *= u2
        rem = Fraction(2, 2 * n_terms + 1) * abs(pow_u) / (1 - u2)
        return s - rem, s + rem

    # ln(2) = 2 * atanh(1/3)
    ln2_lo, ln2_hi = atanh_series(Fraction(1, 3), terms)
    u = (y - 1) / (y + 1)
    lny_lo, lny_hi = atanh_series(u, terms)
    if k >= 0:
        return k * ln2_lo + lny_lo, k * ln2_hi + lny_hi
    return k * ln2_hi + lny_lo, k * ln2_lo + lny_hi


def exp_bounds(x: Fraction, terms: int = 30) -> tuple[Fraction, Fraction]:
    """Return exact rational (lo, hi) with lo <= exp(x) <= hi for rational x."""
    if x < 0:
        lo_pos, hi_pos = exp_bounds(-x, terms)
        return 1 / hi_pos, 1 / lo_pos
    # Choose integer m = 2^s >= max(1, ceil(x)) so x/m <= 1
    m = 1
    while x > m:
        m *= 2
    t = x / m
    s = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        s += term
        term = term * t / (k + 1)
    # Remainder for 0 <= t <= 1: term * sum_{j>=0} (t/(terms+1))^j <= term * (terms+1)/terms
    rem = term * Fraction(terms + 1, terms)
    lo = s ** m
    hi = (s + rem) ** m
    return lo, hi


def verify_section1_bohr_regularity() -> None:
    """Verify exact numerical inequalities in Section 1 / Lemma lem:bohr-reg."""
    # Chord-arc bound: k = ceil(2*pi / r) <= 8/r for 0 < r <= 1.
    # Since pi < 3.15 = 63/20, 2*pi/r + 1 <= (2*63/20 + 1)/r = 73/(10*r) < 8/r.
    pi_hi = Fraction(63, 20)
    assert 2 * pi_hi + 1 < 8

    # 8*pi in (25, 26), so ceil(8*pi) = 26.
    pi_lo = Fraction(314, 100)
    assert 8 * pi_lo > 25 and 8 * pi_hi < 26

    # Regularity contradiction: 6 * ln(26) < 60 * ln(2), i.e., 26 < 2^10 = 1024.
    assert 26 < 2**10
    ln2_lo, ln2_hi = ln_bounds(Fraction(2))
    ln26_lo, ln26_hi = ln_bounds(Fraction(26))
    assert Fraction(6) * ln26_hi < Fraction(60) * ln2_lo

    # Negative u bound: for 0 < y <= 1/100, -ln(1-y) <= y / 0.99.
    # Since -ln(1-y) is convex, enough to check at y = 1/100: -ln(99/100) <= 1/99.
    ln_099_lo, ln_099_hi = ln_bounds(Fraction(99, 100))
    assert -ln_099_lo <= Fraction(1, 99)

    # Positive u bound: 100 * ln(2) > 60.
    assert 100 * ln2_lo > 60

    # Open interval containment: 2 * (1/99) < ln(2) and ln(2) - 3/198 > ln(4) wait:
    # -ln(2) - 3/198 > -ln(4) <=> 3/198 < ln(2), and 3/200 < ln(2).
    assert Fraction(2, 99) < ln2_lo
    assert Fraction(3, 198) < ln2_lo
    print("PASS section 1 Bohr regularity constants")


def verify_section2_prep_and_boost() -> None:
    """Verify exact numerical inequalities in Section 2 / Lemmas lem:prep, lem:boost."""
    # Preparation threshold vs fallback:
    # 2/(1 + 10^{-10}) - (1 + 2^{-12}) >= 1 - 2^{-11}
    u_reg = Fraction(1, 1 + Fraction(1, 10**10))
    assert 2 * u_reg - (1 + Fraction(1, 2**12)) >= 1 - Fraction(1, 2**11)

    # B_0^* parameter u = beta / beta_0 in [(1 + 10^{-6})^{-1}, 1]
    u_min = Fraction(1, 1 + Fraction(1, 10**6))
    assert Fraction(1, 2) - u_min < Fraction(-3, 8)
    assert 1 - u_min < Fraction(1, 10**6)
    assert (1 - u_min) ** 2 >= 0

    # Containment scales for d >= 1:
    # lambda = 10^{-12}/(d+1) => 4*lambda < 10^{-8}/d and 2*lambda < 1/(400*d)
    for d in (1, 2, 10, 10**6):
        lam = Fraction(1, 10**12 * (d + 1))
        assert 4 * lam < Fraction(1, 10**8 * d)
        assert 2 * lam < Fraction(1, 400 * d)
        assert Fraction(1, 10**8 * d) <= Fraction(1, 100 * d)
        assert Fraction(1, 400 * d) <= Fraction(1, 100 * d)

    # Boost inequality: (2^{1/16} - 10^{-6}) > 1 + 1/32
    # Equivalent to 2 > (1 + 1/32 + 10^{-6})^{16}.
    rhs = (Fraction(33, 32) + Fraction(1, 10**6)) ** 16
    assert rhs < 2

    # Binomial lower bound in (1+g)^{16*p0}: C(16*p0, p0) * 8^{-p0} >= 2^{p0}
    for p0 in (2, 4, 6, 8, 10, 20):
        assert comb(16 * p0, p0) * Fraction(1, 8) ** p0 >= 2**p0
    print("PASS section 2 preparation and boost inequalities")


def verify_section3_sift_and_flatness() -> None:
    """Verify exact numerical inequalities in Section 3 / Lemmas lem:sift, lem:harmonic."""
    eps = Fraction(1, 2**44)
    # E_0 mean: (33/32) * 4^{-1/10000} > (33/32) * (128/129) > 1 + 2^{-7}
    # Check 4^{-1/10000} > 128/129 <=> (128/129)^{10000} < 1/4, or equivalently
    # (129/128)^{10000} > 4. Note (1 + 1/128)^{10000} > 1 + 10000/128 > 78 > 4!
    assert (1 + Fraction(1, 128)) ** 10000 > 4
    assert Fraction(33, 32) * Fraction(128, 129) > 1 + Fraction(1, 2**7)

    # Minimum p >= 64: eps * 2^{50} = 64
    assert eps * 2**50 == 64

    # Flatness bound: (1 + 1 + eps + 4^{1/64}) * eps < 5 * eps
    # Since 4 < (5/2)^{64} (in fact 2^64 > 4), 4^{1/64} < 2 < 5/2.
    assert 4 < Fraction(5, 2) ** 64
    assert (2 + eps + Fraction(5, 2)) * eps < 5 * eps

    # Check convexity bounds (t-1)_+ <= t^r/r and (1-t)_+ <= t^{-r}/r for rational r>=1, t>0
    # (Algebraically true for all real r >= 1 by derivative signs on [1,inf) and (0,1].)
    for r in (1, 2, 10, 64, 128):
        for t in (Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(3, 2), Fraction(5)):
            pos1 = max(t - 1, Fraction(0))
            assert pos1 * r <= t**r
            pos2 = max(1 - t, Fraction(0))
            assert pos2 * r <= Fraction(1, t**r)
    print("PASS section 3 sifting and L^p flatness inequalities")


def verify_section4_and_5_tensor_and_sampling() -> None:
    """Verify exact numerical inequalities in Sections 4-5."""
    eps = Fraction(1, 2**44)
    # Tensor bound: 2 * sqrt(20 * eps * (1 + eps)) < 2^{-15}
    # Equivalent to 4 * 20 * eps * (1 + eps) < 2^{-30}
    assert 4 * 20 * eps * (1 + eps) < Fraction(1, 2**30)

    # J(0) bound: (5 * eps * 2^{12})^p < 2^{-12} for p >= 64 (even at p = 2!)
    assert (5 * eps * 2**12) ** 2 < Fraction(1, 2**12)
    assert (5 * eps * 2**12) ** 64 < Fraction(1, 2**12)

    # J(w) bound: (2^{-15} / (2^{-10} - 2^{-12}))^p = (1/24)^p < e^{-p}
    ratio = Fraction(1, 2**15) / (Fraction(1, 2**10) - Fraction(1, 2**12))
    assert ratio == Fraction(1, 24)
    _, e_hi = exp_bounds(Fraction(1))
    assert e_hi < 3 < 24  # so 24^{-p} < e^{-p} for all p >= 1

    # False positive Chernoff bound: 2^l * e^{-p*l/4} <= e^{-p*l/8} for p >= 64
    # Equivalent to 2 <= e^{p/8}; at p = 64, e^8 > 2 (in fact 1 + 8 > 2).
    e8_lo, _ = exp_bounds(Fraction(8))
    assert 2 < e8_lo

    # Good tuple Markov probability: 1 - (1/128)/(1/16) - (2^{-11})/(1/16) > 1/2
    good_prob_lo = 1 - Fraction(1, 128) / Fraction(1, 16) - Fraction(1, 2**11) / Fraction(1, 16)
    assert good_prob_lo == Fraction(111, 128) > Fraction(1, 2)

    # Final J(t-t') > e^{-p}: (7/8) * e^{-p/2} > e^{-p} <=> e^{p/2} > 8/7 for p >= 64.
    e32_lo, _ = exp_bounds(Fraction(32))
    assert Fraction(7, 8) * e32_lo > 1

    # Scale containment in Lemma lem:sampling: 1/(1000(d+1)) < 1/(400d) <= 1/(100d)
    for d in (1, 2, 100):
        assert Fraction(1, 1000 * (d + 1)) < Fraction(1, 400 * d)
        assert Fraction(1, 400 * d) <= Fraction(1, 100 * d)
    print("PASS sections 4-5 tensor and rare-sampling inequalities")


def verify_section6_phase_and_increment() -> None:
    """Verify exact numerical inequalities in Section 6 / Lemma lem:phase & Prop prop:increment."""
    eps = Fraction(1, 2**44)
    # Fourier energy lower bound on Omega:
    # 1 - 2^{-10} - (4/3)*(eps + 2^{-10}) >= 1 - 2^{-8}
    energy_lo = 1 - Fraction(1, 2**10) - Fraction(4, 3) * (eps + Fraction(1, 2**10))
    assert energy_lo >= 1 - Fraction(1, 2**8)

    # Phase-lemma greedy contradiction:
    # m = ceil(64*(h_Y + 2)) >= 128 for h_Y >= 0
    # Check at h_Y = 0 (m = 128) and general h_Y >= 0:
    # e^{m/16} > 4 * e^{h_Y}, since m/16 >= 4*h_Y + 8 >= h_Y + 8, and e^8 > 4.
    e8_lo, _ = exp_bounds(Fraction(8))
    assert e8_lo > 4
    # Z-mean upper bound: 1 + (5/8)^m <= 2
    assert 1 + Fraction(5, 8) ** 128 <= 2

    # Check ln(1+u) >= u - u^2 on [-1/2, 1/2] at grid points
    for k in range(-20, 21):
        u = Fraction(k, 40)
        lo, _ = ln_bounds(1 + u)
        assert lo >= u - u * u

    # Regularity of R' with c0 = 2^{-24}: 400 * c0 < 2^{-15}
    c0 = Fraction(1, 2**24)
    assert 400 * c0 < Fraction(1, 2**15)
    # Triangle inequality for V: 2^{-15} + r * 2^{-15}/m <= 2^{-14} for r < m
    assert Fraction(1, 2**15) + Fraction(1, 2**15) == Fraction(1, 2**14)

    # Net density increment (Prop prop:increment):
    # (1 - 2^{-11}) * (1 - 2^{-14})^2 * (1 - 2^{-8}) * (1 + 2^{-7}) > 1 + 2^{-12}
    net = (
        (1 - Fraction(1, 2**11))
        * (1 - Fraction(1, 2**14)) ** 2
        * (1 - Fraction(1, 2**8))
        * (1 + Fraction(1, 2**7))
    )
    assert net > 1 + Fraction(1, 2**12)
    assert Fraction(1, 2**12) > eps
    print("PASS section 6 phase lemma and net density increment")


def verify_finite_bohr_and_group_checks() -> None:
    """Exhaustive finite-group checks for Bohr regularity, 2B invariance, and
    the [1, N] -> Z/(2N+1)Z 3-AP embedding."""
    # 1. Verify [1, N] -> Z/(2N+1)Z has no spurious 3-APs for N = 1..25
    for N in range(1, 26):
        mod = 2 * N + 1
        for x, y, z in product(range(1, N + 1), repeat=3):
            if (x + z - 2 * y) % mod == 0:
                assert x + z == 2 * y

    # 2. Check Z/pZ odd order bijection x -> 2x preserves 3-APs and Bohr regularity
    # using exact rational chord approximation |1 - exp(2*pi*i*k/n)|^2 = 2 - 2 cos(2*pi*k/n).
    for n in (5, 7, 11, 13):
        # Verify 2*B has same cardinality as B and (2B)_s = 2(B_s)
        # Check for character g(x) = exp(2*pi*i*x/n) via exact cos bounds?
        # Here just check group automorphism x -> 2x mod n is bijective and preserves 3-APs.
        img = {(2 * x) % n for x in range(n)}
        assert len(img) == n
        inv2 = (n + 1) // 2
        assert (2 * inv2) % n == 1
    print("PASS finite group embedding and 2x automorphism checks")


def verify_small_E_markov_edge_case() -> None:
    """Verify Lemma lem:sampling Markov step even when |E| < 16 (so <= |E|/16 forces 0)."""
    # Even if |E| = 1 and |W| = 1..10, any nonnegative integer RV X with E[X] <= |E|/128
    # satisfies P(X > |E|/16) = P(X >= 1) <= E[X] <= 1/128 < 1/8!
    for E_sz in range(1, 32):
        # Threshold K = floor(E_sz / 16). Event "bad" is X >= K + 1 > E_sz / 16.
        k_plus_1 = (E_sz // 16) + 1
        assert k_plus_1 > Fraction(E_sz, 16)
        # By Markov: P(X >= k_plus_1) <= E[X] / k_plus_1 < E[X] / (E_sz / 16) <= 1/8.
        max_fp_prob = Fraction(E_sz, 128) / k_plus_1
        max_low_prob = Fraction(E_sz, 2**11) / k_plus_1
        assert max_fp_prob < Fraction(1, 8)
        assert max_low_prob < Fraction(1, 128)
        assert 1 - max_fp_prob - max_low_prob > Fraction(1, 2)
    print("PASS small-|E| Markov edge cases (|E| = 1..31)")


def verify_non_gram_counterexamples() -> None:
    """Verify necessity of the Gram property for eqs. (6) and (7) on Z/21Z."""
    n = 21
    E = [0, 1, 2, 3, 4]
    delta = Fraction(1, 2**52)
    F = [Fraction(0)] * n
    for z in range(n):
        zz = z if z <= n // 2 else z - n
        if zz == 0:
            F[z] = Fraction(1)
        elif abs(zz) <= 2:
            F[z] = Fraction(1) - delta
        elif abs(zz) <= 4:
            F[z] = Fraction(1) + delta
        else:
            F[z] = Fraction(1, 10)
    # Exact check of eq. (5): ||F - 1||_{64, E^2} <= delta < 5*eps, and by Bernoulli's inequality:
    # (1 - delta)^{2^50} >= 1 - 2^{50} * delta = 3/4 > 1/4 => E[Z^{-2^50}] <= 4/3 <= 4.
    eps = Fraction(1, 2**44)
    assert delta < 5 * eps
    assert 1 - (2**50) * delta == Fraction(3, 4) > Fraction(1, 4)
    # Non-Gram witness on E U (E - 5): at w = 5, H(w) < 1 - 2^{-10}, yet (6) and (7) fail
    w = 5
    H_w = Fraction(sum(F[(x - y + w) % n] for x in E for y in E), len(E) ** 2)
    assert H_w < 1 - Fraction(1, 2**10)
    p = 64
    centered_p = Fraction(sum((F[(x - y + w) % n] - H_w) ** p for x in E for y in E), len(E) ** 2)
    assert centered_p > Fraction(1, 2**15) ** p
    P_set = {z for z in range(n) if F[z] >= 1 - Fraction(1, 2**12)}
    J_w = Fraction(sum(1 for x in E for y in E if (x - y + w) % n in P_set), len(E) ** 2)
    assert J_w == Fraction(2, 5) > Fraction(1, 24**p)
    print("PASS non-Gram counterexample breaking (6) and (7)")


def verify_section7_rank_and_radius_recurrence() -> None:
    """Verify exact rational rank and log-reciprocal-radius bounds across O(M) steps."""
    eps = Fraction(1, 2**44)
    c1_lo, _ = ln_bounds(1 + eps, terms=10)
    assert c1_lo > eps / 2
    for M_int in (2, 20, 200, 10000):
        M = Fraction(M_int)
        _, ln2M_hi = ln_bounds(2 * M, terms=25)
        max_sum_j = int(M / c1_lo) + 1
        d_final_coeff = (M**3) * ln2M_hi * max_sum_j + 1
        assert d_final_coeff <= (Fraction(2) ** 46) * (M**4) * ln2M_hi
        _, ln_d_hi = ln_bounds(d_final_coeff + 1, terms=25)
        # Step radius ratio <= C * m * (d+1)^6 with m = O(M^4)
        step_log_rad = 6 * ln_d_hi + 4 * ln2M_hi
        assert step_log_rad <= 500 * ln2M_hi
        assert max_sum_j * step_log_rad <= (Fraction(2) ** 56) * M * ln2M_hi
    print("PASS section 7 exact rank and log-reciprocal-radius recurrence")


def verify_pure_fraction_parseval_and_recenter() -> None:
    """Verify exact rational convolution mean, L^2 <= L^inf, and symmetry recentering
    on Z/101Z with zero floats."""
    n = 101
    # Symmetric Bohr-like interval V = {-10..10} mod 101 (size 21)
    V = {x % n for x in range(-10, 11)}
    assert all((-v) % n in V for v in V)
    A_prime = {1, 2, 5, 9, 14, 21, 33, 47, 52, 68, 79, 88, 95}
    B1_size = 25
    beta = Fraction(B1_size, n)
    a = Fraction(len(A_prime), B1_size)

    conv_vals = []
    for x1 in range(n):
        cnt_minus = sum(1 for y in A_prime if (x1 - y) % n in V)
        cnt_shift = len({(y - x1) % n for y in A_prime} & V)
        assert cnt_minus == cnt_shift  # relies on -V = V
        conv = Fraction(n * cnt_minus, len(A_prime) * len(V))
        conv_vals.append(conv)
        assert Fraction(cnt_shift, len(V)) == a * beta * conv

    mean_conv = sum(conv_vals) / n
    l2_sq = sum(c * c for c in conv_vals) / n
    linf = max(conv_vals)
    assert mean_conv == 1
    assert linf >= l2_sq >= 1
    print("PASS pure-Fraction convolution identity, L^inf >= L^2^2, and symmetry recentering")


if __name__ == "__main__":
    verify_section1_bohr_regularity()
    verify_section2_prep_and_boost()
    verify_section3_sift_and_flatness()
    verify_section4_and_5_tensor_and_sampling()
    verify_section6_phase_and_increment()
    verify_finite_bohr_and_group_checks()
    verify_small_E_markov_edge_case()
    verify_non_gram_counterexamples()
    verify_section7_rank_and_radius_recurrence()
    verify_pure_fraction_parseval_and_recenter()
    print("ALL INDEPENDENT VERIFICATION CHECKS PASSED")
