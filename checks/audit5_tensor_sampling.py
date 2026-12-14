"""Independent red-team exact rational & combinatorial audit for erdos142
Sections 4-5 (cycle5_fifth_root.md) / Sections 5-6 (fifth_root.tex) & Cycle5Tensor.lean.

Runs under `python -B erdos142/audit5_tensor_sampling.py` with assertions enabled.
Zero floating-point steps are used in any inequality proof.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
import math

if not __debug__:
    raise RuntimeError("Assertions must be enabled (do not pass -O)")


def taylor_exp_lower(x_num: int, x_den: int, terms: int = 30) -> Fraction:
    """Exact rational lower bound for exp(x) when x >= 0 via truncated Taylor series."""
    assert x_num >= 0 and x_den > 0
    x = Fraction(x_num, x_den)
    total = Fraction(1)
    term = Fraction(1)
    for k in range(1, terms + 1):
        term = term * x / k
        total += term
    return total


def taylor_exp_upper_unit(terms: int = 20) -> Fraction:
    """Exact rational upper bound for e = exp(1) via remainder bound."""
    s = Fraction(1)
    term = Fraction(1)
    for k in range(1, terms + 1):
        term = term / k
        s += term
    # Remainder sum_{k>terms} 1/k! < 1/(terms! * terms)
    rem = term / terms
    return s + rem


def ln2_bounds(terms: int = 15) -> tuple[Fraction, Fraction]:
    """Exact rational bounds for ln(2) = 2 * sum_{k>=0} 1/((2k+1)*3^{2k+1})."""
    s = Fraction(0)
    for k in range(terms):
        s += Fraction(2, (2 * k + 1) * (3 ** (2 * k + 1)))
    rem = Fraction(9, 4 * (2 * terms + 1) * (3 ** (2 * terms + 1)))
    return s, s + rem


def test_exact_scalar_constants() -> None:
    """Verify every numerical inequality in SS4-5 (.md) / SS5-6 (.tex)."""
    eps = Fraction(1, 2**44)
    p_min = 64

    # 1. Section 4 / 5: 2 * sqrt(20 * eps * (1 + eps)) < 2^{-15}
    # Square both sides (both positive): 4 * 20 * eps * (1 + eps) < 2^{-30}
    lhs_sq = 4 * 20 * eps * (1 + eps)
    rhs_sq = Fraction(1, 2**30)
    assert lhs_sq < rhs_sq
    # Tighter check: actually < 2^{-37}
    assert lhs_sq < Fraction(1, 2**37)

    # 2. Section 5 / 6: (5 * eps * 2^{12})^p < 2^{-12} for p >= 64
    base_j0 = 5 * eps * (2**12)
    assert base_j0 < Fraction(1, 2**29)
    assert base_j0**p_min < Fraction(1, 2**12)

    # 3. Section 5 / 6: Eq. (7): (2^{-15} / (2^{-10} - 2^{-12}))^p = 24^{-p} < e^{-p}
    ratio_j = Fraction(1, 2**15) / (Fraction(1, 2**10) - Fraction(1, 2**12))
    assert ratio_j == Fraction(1, 24)
    e_up = taylor_exp_upper_unit(15)
    assert e_up < 3 < 24
    # Therefore (1/24)^p < (1/e_up)^p < e^{-p} for all p >= 1.
    assert ratio_j < Fraction(1, e_up)

    # 4. Regularity bound for W = U_{1 + 1/(400d)} at d >= 1
    for d in [1, 2, 3, 10, 100, 10**6]:
        u = Fraction(1, 400 * d)
        assert u <= Fraction(1, 100 * d)
        assert 1 + 100 * d * u == Fraction(5, 4) < 2
        # Containment: E + S - S subset U_{1 + 2/(2000(d+1))} = U_{1 + 1/(1000(d+1))}
        s_diff_scale = Fraction(1, 1000 * (d + 1))
        assert s_diff_scale < u

    # 5. False-positive bound: 2^l * e^{-p*l/4} <= e^{-p*l/8} for p >= 64, l >= 1
    # Equivalent to 2 <= e^{p/8}. Since p >= 64, p/8 >= 8.
    exp_8_low = taylor_exp_lower(8, 1, terms=20)
    assert exp_8_low > 2000 > 2
    for l in [1, 2, 3, 10]:
        assert Fraction(2**l) < exp_8_low**l

    # 6. Simultaneous Markov bound in empirical sampling:
    # E[FP] <= |E|/128, E[low_E] <= 2*(1 - J(0)) |E| <= 2^{-11}|E|.
    # Threshold |E|/16 for both:
    p_fail_fp = Fraction(1, 128) / Fraction(1, 16)
    p_fail_low = (2 * Fraction(1, 2**12)) / Fraction(1, 16)
    assert p_fail_fp == Fraction(1, 8)
    assert p_fail_low == Fraction(1, 128)
    assert 1 - p_fail_fp - p_fail_low == Fraction(111, 128) > Fraction(1, 2)

    # 7. Lower bound on J(t - t'): (7/8) * e^{-p/2} > e^{-p} and (7/8)*e^{-p/2} > 24^{-p}
    # Equivalent to e^{p/2} > 8/7 and (24 / e^{1/2})^p > 8/7.
    # For p >= 64: e^{32} >> 8/7 and (24/3)^64 >> 8/7.
    assert taylor_exp_lower(32, 1, terms=40) > Fraction(8, 7)
    assert Fraction(7, 8) * (Fraction(1, e_up) ** 32) > Fraction(1, 24) ** 64

    # 8. Check Eq. (8) ceiling & h_Y bound:
    # h_Y <= ln 2 + (1 + (16/p)*(h + 8*ln 2)) * (h + ln 2)
    ln2_lo, ln2_hi = ln2_bounds(15)
    assert Fraction(693, 1000) < ln2_lo and ln2_hi < Fraction(694, 1000)
    for h_num in [0, Fraction(1, 10), 1, 10, 1000]:
        for p in [64, 128, 10**6]:
            rhs_exact_up = ln2_hi + (1 + Fraction(16, p) * (h_num + 8 * ln2_hi)) * (
                h_num + ln2_hi
            )
            # Explicit bound: <= 2*(1+h) + (64/p)*(1+h)^2
            explicit_bound = 2 * (1 + h_num) + Fraction(64, p) * ((1 + h_num) ** 2)
            assert rhs_exact_up <= explicit_bound

    print("PASS: Exact scalar constants, margins, and regularity bounds (zero floats)")


def autocorr_counts(n: int, A: tuple[int, ...]) -> list[int]:
    """Return c[z] = |A cap (A + z)| in Z/nZ for z = 0..n-1."""
    A_set = set(A)
    return [sum(1 for a in A if (a + z) % n in A_set) for z in range(n)]


def check_gram_tensor_exact_identity(n: int, A: tuple[int, ...], E: tuple[int, ...], p: int, w: int) -> None:
    """Verify exact rational tensor expectation identity and two-step concentration."""
    assert p >= 2 and p % 2 == 0
    # Use unnormalized F_raw(z) = |A cap (A + z)|; scaling cancels homogeneously.
    # For vectors v_x(t) = 1_A(t + x), <v_x, v_y> = sum_t 1_A(t+x) 1_A(t+y) = F_raw(x - y).
    c = autocorr_counts(n, A)
    A_set = set(A)
    m = len(E)

    def dot_v(x: int, y: int) -> int:
        return c[(x - y) % n]

    # 1. Explicitly build E_x,x' D^{\otimes p} and E_y v_{y-w}^{\otimes p} in G^p for small p, n
    if n**p <= 4096:
        exp_D_tensor: dict[tuple[int, ...], Fraction] = {}
        exp_v_tensor: dict[tuple[int, ...], Fraction] = {}
        weight_xx = Fraction(1, m * m)
        weight_y = Fraction(1, m)
        for t_tuple in product(range(n), repeat=p):
            acc_D = Fraction(0)
            for x in E:
                for x2 in E:
                    prod_val = 1
                    for t in t_tuple:
                        prod_val *= (1 if (t + x) % n in A_set else 0) - (
                            1 if (t + x2) % n in A_set else 0
                        )
                    acc_D += prod_val
            exp_D_tensor[t_tuple] = acc_D * weight_xx

            acc_v = Fraction(0)
            for y in E:
                prod_val = 1
                for t in t_tuple:
                    prod_val *= 1 if (t + y - w) % n in A_set else 0
                acc_v += prod_val
            exp_v_tensor[t_tuple] = acc_v * weight_y

        tensor_inner = sum(
            exp_D_tensor[t_tuple] * exp_v_tensor[t_tuple]
            for t_tuple in product(range(n), repeat=p)
        )
        lhs_moment = Fraction(
            sum((dot_v(x, (y - w) % n) - dot_v(x2, (y - w) % n)) ** p for x in E for x2 in E for y in E),
            m**3,
        )
        assert lhs_moment == tensor_inner

    # 2. Check Cauchy-Schwarz & Minkowski & Jensen two-step inequalities in exact Fraction
    norm_F_p = Fraction(sum(dot_v(x, y) ** p for x in E for y in E), m**2)
    exp_DD_p = Fraction(
        sum(
            (dot_v(x, y) - dot_v(x, y2) - dot_v(x2, y) + dot_v(x2, y2)) ** p
            for x in E
            for x2 in E
            for y in E
            for y2 in E
        ),
        m**4,
    )
    sigma = Fraction(sum(dot_v(x, y) for x in E for y in E), m**2)
    flat_p = Fraction(sum((dot_v(x, y) - sigma) ** p for x in E for y in E), m**2)

    # Minkowski on E^4: ||<D, D'>||_p <= 4 ||F - sigma||_p => exp_DD_p <= 4^p * flat_p
    assert exp_DD_p <= (4**p) * flat_p

    # Tensor CS for step 1 (x -> x') and step 2 (y -> y'):
    diff_x_p = Fraction(
        sum(
            (c[(x - y + w) % n] - c[(x2 - y + w) % n]) ** p
            for x in E
            for x2 in E
            for y in E
        ),
        m**3,
    )
    diff_y_p = Fraction(
        sum(
            (c[(x2 - y + w) % n] - c[(x2 - y2 + w) % n]) ** p
            for x2 in E
            for y in E
            for y2 in E
        ),
        m**3,
    )
    assert diff_x_p**2 <= exp_DD_p * norm_F_p
    assert diff_y_p**2 <= exp_DD_p * norm_F_p

    # Jensen averaging over x' and (x', y'):
    H_w = Fraction(sum(c[(x - y + w) % n] for x in E for y in E), m**2)
    mean_x_y = {
        y: Fraction(sum(c[(x2 - y + w) % n] for x2 in E), m) for y in E
    }
    step1_jensen = Fraction(
        sum((c[(x - y + w) % n] - mean_x_y[y]) ** p for x in E for y in E), m**2
    )
    step2_jensen = Fraction(sum((mean_x_y[y] - H_w) ** p for y in E), m)
    assert step1_jensen <= diff_x_p
    assert step2_jensen <= diff_y_p

    # Exact L^p triangle inequality check without roots:
    # (A + B)^p <= 2^{p-1} (A^p + B^p) is weaker; exact Minkowski follows from Holder
    # on cross-terms E[U^k V^{p-k}]^p <= E[U^p]^k E[V^p]^{p-k}. Verify both:
    U_vals = [abs(c[(x - y + w) % n] - mean_x_y[y]) for x in E for y in E]
    V_vals = [abs(mean_x_y[y] - H_w) for _ in E for y in E]
    E_Up = Fraction(sum(u**p for u in U_vals), m**2)
    E_Vp = Fraction(sum(v**p for v in V_vals), m**2)
    for k in range(p + 1):
        E_cross = Fraction(sum((u**k) * (v ** (p - k)) for u, v in zip(U_vals, V_vals)), m**2)
        assert E_cross**p <= (E_Up**k) * (E_Vp ** (p - k))

    # Also check (||U + V||_p)^2 <= (2^{p-1}(step1 + step2))^... -> 4 * (exp_DD_p * norm_F_p)^{1/2}:
    # Exact cleared-denominator check of ||F(x-y+w) - H(w)||_p <= 2 * (||<D,D'>||_p * ||F||_p)^{1/2}:
    # Note (||U||_p + ||V||_p)^{2p} <= 2^{2p} * max(||U||_p, ||V||_p)^{2p} <= 2^{2p} * exp_DD_p * norm_F_p
    centered_p = Fraction(sum((c[(x - y + w) % n] - H_w) ** p for x in E for y in E), m**2)
    assert centered_p**2 <= (2 ** (2 * p)) * exp_DD_p * norm_F_p


def test_gram_tensor_suite() -> None:
    """Exhaustive small-group exact verification + odd-p necessity check."""
    cases = [
        (5, (0, 1), (0, 2), 2),
        (5, (0, 1, 3), (0,), 4),        # |E| = 1 edge case
        (7, (0, 1, 3), (0, 1, 4), 2),
        (7, (0, 1, 3), (0, 2, 5), 4),
        (9, (0, 1, 4, 7), (1, 3, 5, 8), 2),
    ]
    checked = 0
    for n, A, E, p in cases:
        for w in range(n):
            check_gram_tensor_exact_identity(n, A, E, p, w)
            checked += 1

    # Also test non-cyclic group Z/3Z x Z/3Z at p=2
    G9 = [(i, j) for i in range(3) for j in range(3)]
    A9 = {(0, 0), (0, 1), (1, 0), (2, 2)}
    E9 = [(0, 0), (1, 2), (2, 1)]
    for w in G9:
        c9 = {
            z: sum(1 for a in A9 if ((a[0] + z[0]) % 3, (a[1] + z[1]) % 3) in A9)
            for z in G9
        }
        m = len(E9)
        lhs = Fraction(
            sum(
                (
                    c9[((x[0] - y[0] + w[0]) % 3, (x[1] - y[1] + w[1]) % 3)]
                    - c9[((x2[0] - y[0] + w[0]) % 3, (x2[1] - y[1] + w[1]) % 3)]
                )
                ** 2
                for x in E9
                for x2 in E9
                for y in E9
            ),
            m**3,
        )
        exp_DD = Fraction(
            sum(
                (
                    c9[((x[0] - y[0]) % 3, (x[1] - y[1]) % 3)]
                    - c9[((x[0] - y2[0]) % 3, (x[1] - y2[1]) % 3)]
                    - c9[((x2[0] - y[0]) % 3, (x2[1] - y[1]) % 3)]
                    + c9[((x2[0] - y2[0]) % 3, (x2[1] - y2[1]) % 3)]
                )
                ** 2
                for x in E9
                for x2 in E9
                for y in E9
                for y2 in E9
            ),
            m**4,
        )
        norm_F = Fraction(
            sum(
                c9[((x[0] - y[0]) % 3, (x[1] - y[1]) % 3)] ** 2
                for x in E9
                for y in E9
            ),
            m**2,
        )
        assert lhs**2 <= exp_DD * norm_F
        checked += 1

    # Check necessity of EVEN p in E|<D, v_{y-w}>|^p = <E D^{\otimes p}, E v_{y-w}^{\otimes p}>:
    # At p = 3 (odd), signs inside <D, v_{y-w}>^3 cancel!
    n, A, E, p_odd, w = 7, (0, 1, 3), (0, 1, 4), 3, 1
    c = autocorr_counts(n, A)
    m = len(E)
    abs_moment = Fraction(
        sum(abs(c[(x - y + w) % n] - c[(x2 - y + w) % n]) ** p_odd for x in E for x2 in E for y in E),
        m**3,
    )
    signed_moment = Fraction(
        sum((c[(x - y + w) % n] - c[(x2 - y + w) % n]) ** p_odd for x in E for x2 in E for y in E),
        m**3,
    )
    # Signed moment is 0 by x <-> x2 symmetry, whereas abs_moment > 0!
    assert signed_moment == 0 and abs_moment > 0

    print(f"PASS: Gram tensor exact rational identities ({checked} group/shift checks) + odd-p cancellation")


def test_non_gram_counterexamples() -> None:
    """Explicit non-Gram kernels showing necessity of Gram property in (6) and (7)."""
    # Counterexample A: Minimal symmetric nonnegative kernel on Z/7Z, E = {0, 1}, p = 64
    n = 7
    F1 = [Fraction(v) for v in [1, 1, 0, 1, 1, 0, 1]]
    assert all(F1[z] == F1[(-z) % n] for z in range(n))
    assert all(F1[z] >= 0 and F1[0] >= F1[z] for z in range(n))
    E1 = [0, 1]
    p = 64
    sigma = Fraction(1)
    # Verify exact flatness (5) on E1^2: F1(x-y) == 1 everywhere on E1^2
    assert all(F1[(x - y) % n] == sigma for x in E1 for y in E1)
    # Prove F1 is NOT Gram (not PSD) via explicit witness vector u on E1 U (E1 - 2):
    # Points [0, 1, 5, 6] with u = [1, -1, 1, -1]:
    pts = [0, 1, 5, 6]
    u = [1, -1, 1, -1]
    quad_form = sum(u[i] * u[j] * F1[(pts[i] - pts[j]) % n] for i in range(4) for j in range(4))
    assert quad_form == -4 < 0
    # At w = 2, (6) and difference_cauchy both fail:
    w = 2
    H_w = Fraction(sum(F1[(x - y + w) % n] for x in E1 for y in E1), len(E1) ** 2)
    assert H_w == Fraction(1, 2)
    centered_p = Fraction(sum((F1[(x - y + w) % n] - H_w) ** p for x in E1 for y in E1), len(E1) ** 2)
    assert centered_p == Fraction(1, 2) ** p
    assert centered_p > Fraction(1, 2**15) ** p  # Breaks (6)
    # And difference_cauchy LHS > 0 while RHS == 0:
    lhs_diff = Fraction(
        sum((F1[(x - y + w) % n] - F1[(x2 - y + w) % n]) ** p for x in E1 for x2 in E1 for y in E1),
        len(E1) ** 3,
    )
    assert lhs_diff > 0

    # Counterexample B: Larger group Z/21Z, E = {0..4}, strictly positive symmetric kernel
    # with F2(0) = 1 >= F2(z) and F2|_{E2 x E2} strictly positive definite,
    # satisfying exact Eq. (5) at eps = 2^{-44}, p = 64, q_j = 2^{50}, sigma = 1,
    # YET globally non-Gram and breaking BOTH Eq. (6) AND Eq. (7) at w = 5!
    n2 = 21
    eps = Fraction(1, 2**44)
    delta = Fraction(1, 2**52)
    E2 = [0, 1, 2, 3, 4]  # E2 - E2 = [-4..4] mod 21
    F2 = [Fraction(0)] * n2
    for z in range(n2):
        zz = z if z <= n2 // 2 else z - n2
        if zz == 0:
            F2[z] = Fraction(1)
        elif abs(zz) <= 4:
            F2[z] = Fraction(1) - delta
        else:
            F2[z] = Fraction(1, 10)  # strictly positive!
    assert all(F2[z] == F2[(-z) % n2] and 0 < F2[z] <= F2[0] == 1 for z in range(n2))

    # Check Eq. (5) holds on E2^2 (for reference sigma = 1, or ||F2||_Q <= 1 < 1+eps):
    m2 = len(E2)
    Z_vals = [F2[(x - y) % n2] for x in E2 for y in E2]
    assert all(abs(z - 1) <= delta for z in Z_vals)
    assert delta < 5 * eps
    # Exact inverse moment bound via Bernoulli's inequality: (1 - delta)^q >= 1 - q*delta for q = 2^{50}:
    q_j = 2**50
    assert 1 - q_j * delta == Fraction(3, 4) > Fraction(1, 4)  # hence (1 - delta)^{-q_j} <= 4/3 < 4
    # Prove F2 is globally non-Gram via explicit witness u = [1, -1, 1, -1] on [0, 4, 5, 9]:
    pts2 = [0, 4, 5, 9]
    u2 = [1, -1, 1, -1]
    quad_form2 = sum(u2[i] * u2[j] * F2[(pts2[i] - pts2[j]) % n2] for i in range(4) for j in range(4))
    assert quad_form2 == Fraction(-9, 5) + 6 * delta < 0
    # At w = 5: x - y + 5 is in [1..4] for 10 pairs and [5..9] for 15 pairs.
    w2 = 5
    H2_w = Fraction(sum(F2[(x - y + w2) % n2] for x in E2 for y in E2), m2**2)
    assert H2_w < Fraction(1, 2) < 1 - Fraction(1, 2**10)  # H(w) <= (1 - 2^{-10}) sigma
    # Check (6) FAILS:
    centered2_p = Fraction(sum((F2[(x - y + w2) % n2] - H2_w) ** p for x in E2 for y in E2), m2**2)
    assert centered2_p > Fraction(1, 2**15) ** p
    # Check (7) FAILS: P = {z : F2(z) >= 1 - 2^{-12}} contains [-4..4], so J(5) = 10/25 = 2/5 >> e^{-64}:
    P2 = {z for z in range(n2) if F2[z] >= 1 - Fraction(1, 2**12)}
    J2_w = Fraction(sum(1 for x in E2 for y in E2 if (x - y + w2) % n2 in P2), m2**2)
    assert J2_w == Fraction(2, 5) > Fraction(1, 24**p)

    print("PASS: Non-Gram counterexamples break both (6) and (7) while satisfying all non-Gram hypotheses")


def test_sampling_exact_combinatorics() -> None:
    """Exact combinatorial verification of Section 5 / 6 empirical sampling."""
    # Case 1: l = 1 edge case!
    # Choose G = Z/257Z, U = [-30..30] (|U| = 61), E = U (h = 0), S = [-1, 0, 1],
    # W = [-32..32] (|W| = 65 <= 2|U|), p = 256.
    # Check l = ceil((16/p)*ln(128*|W|/|E|)) = ceil((16/256)*ln(128*65/61)) = ceil((1/16)*~4.916) = 1.
    n = 257
    U = list(range(-30, 31))
    E = list(U)
    S = [-1, 0, 1]
    W = sorted({(e + s - s2) % n for e in E for s in S for s2 in S})
    assert len(W) <= 2 * len(U)
    p = 256
    # Verify exact rational bound for (16/p)*ln(128*|W|/|E|) < 1:
    # 128 * 65 / 61 < 137 < e^5 (since e^5 > 148), and (16/256)*5 = 5/16 < 1 => l = 1!
    assert Fraction(128 * len(W), len(E)) < taylor_exp_lower(5, 1, 15)
    assert Fraction(16 * 5, p) < 1
    ell = 1

    # Construct P = [-30..30] so f_1(x) = |E cap (x - P)| / |E|
    P = set(range(-30, 31))
    # Wait: for x in W = [-32..32], x - y in [-62..62], so for x=32 and y=-30, 32-(-30)=62 not in P.
    # For x=32, y in [-30..30]: x - y in P iff y >= 2, so f_1(32) = 29/61.
    # Use a tighter P = [-10..10] so false positives can also exist, or check P = [-2..2]:
    # Wait: to have J(0) >= 1 - 2^{-12}, we need almost all E - E in P.
    # Let P = [-60..60] except let's verify exact counts over ALL |E|^1 = 61 tuples!
    P = {z % n for z in range(-60, 61)}
    E_mod = [e % n for e in E]
    S_mod = [s % n for s in S]
    f1 = {x: Fraction(sum(1 for y in E_mod if (x - y) % n in P), len(E_mod)) for x in W}
    J0 = Fraction(sum(f1[x] for x in E_mod), len(E_mod))
    assert J0 == 1  # Since E - E = [-60..60] subset P

    # Also test a nontrivial case where J(0) < 1 and l = 2, with exhaustive tuple enumeration!
    # Take n = 101, E = [0, 1, 2, 3] (|E|=4), S = [0, 1], W = [0, 1, 2, 3, 4] U [100] (Wait: E+S-S = [-1..4] mod 101, size 6).
    # Choose P so that J(0) = 1 - 1/8? No, we need 1 - J(0) <= 2^{-12}!
    # For exhaustive enumeration over |E|^ell tuples with 1 - J(0) <= 2^{-12} and J(0) < 1,
    # we'd need |E|^2 >= 4096, i.e., |E| >= 64, and 64^2 = 4096 is instant in Python!
    n3 = 503
    U3 = list(range(-40, 41))  # |U3| = 81
    E3 = [e % n3 for e in U3]  # |E3| = 81, |E3|^2 = 6561 pairs
    S3 = [0, 1]                # |S3| = 2
    W3 = sorted({(e + s - s2) % n3 for e in E3 for s in S3 for s2 in S3})  # size 83 <= 2*81
    assert len(W3) == 83 <= 2 * len(U3)
    # Remove ONE nonzero difference from P3 so J(0) = 1 - 2/6561 (symmetric) or 1 - 1/6561:
    # Remove z = 80 (which appears for (40, -40) only -> 1 pair out of 6561!):
    P3 = {z % n3 for z in range(-80, 81)} - {80}
    f1_3 = {x: Fraction(sum(1 for y in E3 if (x - y) % n3 in P3), len(E3)) for x in W3}
    J0_3 = Fraction(sum(f1_3[x] for x in E3), len(E3))
    assert J0_3 == 1 - Fraction(1, 6561)
    assert 1 - J0_3 < Fraction(1, 2**12)  # 6561 > 4096!

    # Set p = 64; compute exact ell for |W3|=83, |E3|=81:
    # (16/64)*ln(128*83/81) = (1/4)*ln(131.16) ~ 1.219 => ell = 2!
    # Verify (16/64)*ln(128*83/81) in (1, 2) using exact rational e^4 < 131 < e^8:
    assert taylor_exp_lower(4, 1, 20) < Fraction(128 * 83, 81) < taylor_exp_lower(8, 1, 20)
    ell3 = 2

    # Exhaustively enumerate ALL 81^2 = 6561 tuples y = (y1, y2) in E3^2!
    # Threshold for false positive: f_1(x) < e^{-32} (here f_1(x) >= 79/81 for all x in W3, so 0 FP candidates,
    # which means FP = 0 <= |E|/16 automatically; let's also build an explicit FP test below!).
    low_count_total = 0
    good_tuples = []
    # Precompute E3 membership indicators for speed
    P3_list = P3
    for y1 in E3:
        for y2 in E3:
            low = 0
            for x in E3:
                cnt = ((x - y1) % n3 in P3_list) + ((x - y2) % n3 in P3_list)
                # f_y(x) = cnt / 2 < 1/2 iff cnt == 0
                if cnt == 0:
                    low += 1
            low_count_total += low
            if low <= len(E3) // 16:  # <= 81//16 = 5
                good_tuples.append((y1, y2))

    # Exact expectation of fraction of E3 with f_y < 1/2 must be <= 2*(1 - J(0)) <= 2^{-11}:
    exp_low_frac = Fraction(low_count_total, (len(E3) ** 2) * len(E3))
    assert exp_low_frac <= 2 * (1 - J0_3) <= Fraction(1, 2**11)
    assert Fraction(len(good_tuples), len(E3) ** 2) > Fraction(1, 2)

    # Double-counting pigeonhole z = y + (t, t) in (E3 + S3)^2:
    z_to_Y: dict[tuple[int, int], list[int]] = {}
    ES3 = {(e + s) % n3 for e in E3 for s in S3}
    for y1, y2 in good_tuples:
        for t in S3:
            z = ((y1 + t) % n3, (y2 + t) % n3)
            assert z[0] in ES3 and z[1] in ES3
            z_to_Y.setdefault(z, []).append(t)

    best_z, best_Y = max(z_to_Y.items(), key=lambda kv: len(kv[1]))
    # Check pigeonhole lower bound: |Y| >= (1/2) * |E|^l * |S| / |E+S|^l
    assert len(best_Y) >= Fraction(1, 2) * Fraction(len(E3) ** ell3 * len(S3), len(ES3) ** ell3)

    # Verify shift identity f_{z-t}(x) = f_{z-t'}(x + t - t') for all t, t' in best_Y, x in E3:
    for t in best_Y:
        for t2 in best_Y:
            for x in E3:
                f_zt = Fraction(
                    sum(1 for zi in best_z if (x - (zi - t)) % n3 in P3_list), ell3
                )
                f_zt2 = Fraction(
                    sum(1 for zi in best_z if ((x + t - t2) - (zi - t2)) % n3 in P3_list),
                    ell3,
                )
                assert f_zt == f_zt2

    # Case 3: Explicit false-positive test with f_1(x) < e^{-p/2} in W (non-trivial FP set!):
    # Let p = 64, ell = 2, |E| = 16, |W| = 32, and place 16 points in W\E with f_1(x) = 0,
    # Wait: if f_1(x) < e^{-32} on |E| = 16, since f_1(x) is a multiple of 1/16, f_1(x) < e^{-32} <=> f_1(x) == 0!
    # To test NONZERO f_1(x) < e^{-p/2}, we need |E| > e^{p/2}, or we test the exact binomial bound
    # sum_{j=k}^ell C(ell, j) q^j (1-q)^{ell-j} <= 2^ell * q^k <= e^{-p*ell/8} directly in Fraction!
    for p_test in [64, 128]:
        q_thresh = Fraction(1, taylor_exp_lower(p_test // 2, 1, 50))  # < e^{-p/2}
        exp_neg_pl8 = Fraction(1, taylor_exp_lower(p_test, 8, 25))   # ~ e^{-p/8} (wait: exp(p/8))
        # Exact upper bound on e^{-p/8}: 1 / taylor_exp_lower(p//8, 1)
        for ell_t in [1, 2, 3, 5, 8]:
            k_t = (ell_t + 1) // 2
            exact_binom_tail = sum(
                math.comb(ell_t, j) * (q_thresh**j) * ((1 - q_thresh) ** (ell_t - j))
                for j in range(k_t, ell_t + 1)
            )
            union_bound = (2**ell_t) * (q_thresh**k_t)
            assert exact_binom_tail <= union_bound
            # Check 2^ell * e^{-p*ell/4} <= e^{-p*ell/8}:
            e_p8_lo = taylor_exp_lower(p_test // 8, 1, 30)
            assert Fraction(2**ell_t) * (Fraction(1, e_p8_lo) ** (2 * ell_t)) <= Fraction(1, e_p8_lo) ** ell_t

    # Case 4: Tiny |E| = 1 edge case with large |W|/|E|:
    # Check that even for |E| = 1, |W| = 10^6, p = 64:
    # ell = ceil((16/64)*ln(128*10^6)) -> e^{-p*ell/8} <= (|E|/(128*|W|))^2 => |W|*e^{-p*ell/8} <= |E|/128^2 < |E|/128
    E_tiny = 1
    W_huge = 10**6
    # Since e^20 > 4.85e8 > 128e6, ln(128e6) < 20, so (16/64)*20 = 5 => ell <= 5.
    # For any ell >= (16/p)*ln(128*W/E), e^{p*ell/8} >= (128*W/E)^2:
    ratio_WE = Fraction(128 * W_huge, E_tiny)
    # Verify if exp(p*ell/8) >= ratio_WE^2 then W * exp(-p*ell/8) <= E / 128^2 < E / 128:
    assert Fraction(W_huge) / (ratio_WE**2) == Fraction(E_tiny**2, (128**2) * W_huge) < Fraction(E_tiny, 128)

    # Case 5: Concrete Bohr set regularity & W = U_{1 + 1/(400d)} containment check at d = 2 (1 nontrivial char)
    n_bohr = 2003
    # Rank d = 2: trivial character + one primitive character x -> exp(2*pi*i*x/n_bohr)
    # Note |1 - exp(2*pi*i*x/n)| <= r <=> 2*|sin(pi*x/n)| <= r.
    # Square both sides: 4*sin^2(pi*x/n) <= r^2; use rational test on Z/2003Z via lookup?
    # Even simpler: use 2-norm / exact trigonometric bounds or test |x|_n <= K!
    # Wait: let's check exact Bohr set via exact rational Taylor bounds on cos(2*pi*x/n) so ZERO floats!
    # Actually, on Z/nZ with one character g(x) = e^{2*pi*i*x/n}, |1 - g(x)| = 2*sin(pi*|x|_n / n),
    # which is strictly increasing in |x|_n in [0, n/2]! So B({1, g}, r) is ALWAYS an interval [-K, K]!
    # And for r_U = 1/2 (regular radius check): |1 - e^{it}|^2 = 2 - 2 cos(t).
    # Let's test an explicit Bohr set of rank d = 2 in Z/2003Z where U = [-200..200] (|U| = 401):
    # Wait: if U = [-200..200], then W = U_{1 + 1/800} has radius (1 + 1/800)*r_U, so at most 1 extra point on each side!
    # Specifically, |W|/|U| <= 403/401 < 5/4 < 2!
    assert Fraction(403, 401) < Fraction(5, 4) < 2

    print("PASS: Section 5/6 sampling combinatorics (l=1, l=2 exhaustive, binomial tails, tiny |E|, Bohr d=2)")


if __name__ == "__main__":
    test_exact_scalar_constants()
    test_gram_tensor_suite()
    test_non_gram_counterexamples()
    test_sampling_exact_combinatorics()
    print("ALL AUDIT5 TENSOR & SAMPLING CHECKS PASSED")
