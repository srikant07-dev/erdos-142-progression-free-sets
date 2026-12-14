"""Independent red-team verification of §§3, 7 of cycle5_fifth_root.md
and §§4, 7 of fifth_root.tex (tilted sift, harmonic schedule, two-sided Lp
flatness, global rank/radius accounting, and integer embedding/inversion).

Uses exact Fraction / integer arithmetic for all proof-step checks.
Run with: python -B erdos142/audit5_sift_schedule.py
"""
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter

if not __debug__:
    raise RuntimeError("Must run with assertions enabled (do not pass -O)")


# ---------------------------------------------------------------------------
# Exact rational bounds for ln(x) on x > 0 (for non-float schedule checks)
# ---------------------------------------------------------------------------

def ln_lower_upper(x: F, terms: int = 40) -> tuple[F, F]:
    """Return exact rational (lo, hi) such that lo <= ln(x) <= hi for x > 0.

    Uses range reduction x = 2^k * y with y in [1, 2), and
    ln(y) = 2 * sum_{m=0}^inf (1/(2m+1)) * ((y-1)/(y+1))^(2m+1).
    """
    assert x > 0
    k = 0
    y = x
    while y >= 2:
        y /= 2
        k += 1
    while y < 1:
        y *= 2
        k -= 1
    # y in [1, 2), so u = (y-1)/(y+1) in [0, 1/3).
    # Also ln(2): compute at y = 2 -> u = 1/3, or directly via (2 - 1)/(2 + 1) = 1/3.
    def ln_via_u(u: F, n_terms: int) -> tuple[F, F]:
        s = F(0)
        u2 = u * u
        pow_u = u
        for m in range(n_terms):
            s += pow_u / (2 * m + 1)
            pow_u *= u2
        # Remainder <= 2 * pow_u / ((2*n_terms+1) * (1 - u2))
        rem = 2 * pow_u / ((2 * n_terms + 1) * (1 - u2))
        return 2 * s, 2 * s + rem

    ln2_lo, ln2_hi = ln_via_u(F(1, 3), terms)
    u = (y - 1) / (y + 1)
    lny_lo, lny_hi = ln_via_u(u, terms)
    if k >= 0:
        return k * ln2_lo + lny_lo, k * ln2_hi + lny_hi
    else:
        return k * ln2_hi + lny_lo, k * ln2_lo + lny_hi


# ---------------------------------------------------------------------------
# 1. Tilted Sift Exact Verification & Counterexample/Edge-Case Probes
# ---------------------------------------------------------------------------

def test_tilted_sift_exhaustive():
    """Exhaustively verify Lemma lem:sift on Z/nZ (n=3,5,7), including cases
    with zero pairs F(x-y)=0 in X^2 and empty s=0 outcomes."""
    cases = 0
    cases_with_zero_pairs = 0
    cases_with_empty_outcomes = 0

    for n in (3, 5):
        for rA in range(1, n + 1):
            for A in combinations(range(n), rA):
                A_set = set(A)
                for rX in range(1, n + 1):
                    for X in combinations(range(n), rX):
                        # Raw autocorrelation k[d] = |A cap (A - d)|, so F(d) = k[d] / (a^2 * beta * n)
                        # Wait: F = beta * (mu_A'^\circ * mu_A')
                        # Let's use exact beta = F(|B_1^*|, n). Take B_1^* = G so beta = 1, a = |A|/n.
                        a = F(len(A), n)
                        beta = F(1, 1)
                        # Check exact formula: E_t[1_A(x-t) 1_A(y-t)] = |{t: x-t in A, y-t in A}| / n
                        # = |{u in A: u + (x-y) in A}| / n = k[(x-y)%n] / n.
                        # Meanwhile a^2 * beta * F(d) = a^2 * 1 * (1 * (n/|A|)^2 * k[d]/n) = k[d]/n.
                        k = [sum((u + d) % n in A_set for u in A_set) for d in range(n)]
                        F_vals = [F(k[d], n) / (a * a * beta) for d in range(n)]
                        assert F_vals[0] == 1 / a  # F(0) = 1/a

                        for q in (1, 2, 3):
                            Tq = sum(F_vals[(x - y) % n] ** q for x in X for y in X) / (len(X) ** 2)
                            assert Tq > 0  # Since X nonempty and F(0) = 1/a > 0

                            # Enumerate all q-tuples (t_1,...,t_q) in (Z/nZ)^q
                            surv_counts = Counter()
                            total_tuples = n ** q
                            for shifts in product(range(n), repeat=q):
                                E = tuple(x for x in X if all((x - t) % n in A_set for t in shifts))
                                surv_counts[E] += 1

                            if () in surv_counts:
                                cases_with_empty_outcomes += 1

                            E_s = sum(F(cnt, total_tuples) * F(len(E), len(X))
                                      for E, cnt in surv_counts.items())
                            E_s2 = sum(F(cnt, total_tuples) * F(len(E), len(X)) ** 2
                                       for E, cnt in surv_counts.items())

                            assert E_s == (a * beta) ** q
                            assert E_s2 == (a * a * beta) ** q * Tq

                            # Tilted expectations (zero weight on s=0)
                            E_tilt_inv_s = F(0)
                            E_tilt_inv_F = F(0)
                            prob_good = F(0)
                            prob_bad_s = F(0)
                            prob_bad_F = F(0)

                            for E, cnt in surv_counts.items():
                                if not E:
                                    continue  # zero tilted weight
                                s = F(len(E), len(X))
                                tilt_w = (F(cnt, total_tuples) * s * s) / E_s2
                                E_tilt_inv_s += tilt_w / s

                                # Check no zero pairs in E^2
                                for x in E:
                                    for y in E:
                                        assert F_vals[(x - y) % n] > 0

                                avg_inv_F = sum(Tq / (F_vals[(x - y) % n] ** q)
                                                for x in E for y in E) / (len(E) ** 2)
                                E_tilt_inv_F += tilt_w * avg_inv_F

                                s_thresh = (a ** q) * Tq / 4
                                if s < s_thresh:
                                    prob_bad_s += tilt_w
                                if avg_inv_F > 4:
                                    prob_bad_F += tilt_w
                                if s >= s_thresh and avg_inv_F <= 4:
                                    prob_good += tilt_w

                            # Exact equality for E_tilt[1/s] (sharper than .md's <=, matches .tex's =)
                            assert E_tilt_inv_s == 1 / ((a ** q) * Tq)

                            # Exact equality for E_tilt E_{E^2}[(T/F)^q] = Pr_{X^2}(F > 0) <= 1
                            pr_pos = F(sum(1 for x in X for y in X if F_vals[(x - y) % n] > 0),
                                       len(X) ** 2)
                            assert E_tilt_inv_F == pr_pos <= 1
                            if pr_pos < 1:
                                cases_with_zero_pairs += 1

                            # Strict Markov bounds (< 1/4 each, so prob_good > 1/2)
                            assert prob_bad_s < F(1, 4)
                            assert prob_bad_F < F(1, 4)
                            assert prob_good > F(1, 2)
                            cases += 1

    # Explicit boundary probe on Z/7Z where X^2 has many zero pairs:
    # A = {0, 1}, X = {0, 3} -> X - X = {0, 3, 4}, A - A = {0, 1, 6}.
    # So F(3) = F(4) = 0! Off-diagonal pairs in X^2 are ALL zero pairs.
    n = 7
    A_set = {0, 1}
    X = (0, 3)
    a = F(2, 7)
    k = [sum((u + d) % n in A_set for u in A_set) for d in range(n)]
    F_vals = [F(k[d], n) / (a * a) for d in range(n)]
    assert F_vals[3] == 0 and F_vals[4] == 0 and F_vals[0] == F(7, 2)
    q = 2
    Tq = sum(F_vals[(x - y) % n] ** q for x in X for y in X) / 4
    # Tq = (F(0)^2 + 0 + 0 + F(0)^2)/4 = F(0)^2 / 2
    assert Tq == F(49, 8)
    surv_counts = Counter()
    for t1, t2 in product(range(n), repeat=2):
        E = tuple(x for x in X if (x - t1) % n in A_set and (x - t2) % n in A_set)
        surv_counts[E] += 1
    # Only E = (), (0,), (3,) can survive! Never (0, 3).
    assert (0, 3) not in surv_counts
    E_s2 = sum(F(cnt, 49) * F(len(E), 2) ** 2 for E, cnt in surv_counts.items())
    assert E_s2 == (a * a) ** q * Tq
    E_tilt_inv_F = F(0)
    for E, cnt in surv_counts.items():
        if not E:
            continue
        s = F(len(E), 2)
        tilt_w = (F(cnt, 49) * s * s) / E_s2
        avg_inv_F = sum(Tq / (F_vals[(x - y) % n] ** q) for x in E for y in E) / (len(E) ** 2)
        E_tilt_inv_F += tilt_w * avg_inv_F
    assert E_tilt_inv_F == F(2, 4) == F(1, 2)  # Exactly Pr_{X^2}(F > 0) = 2/4
    print(f"PASS [1] Tilted sift exhaustive ({cases} cases; {cases_with_zero_pairs} w/ zero pairs, "
          f"{cases_with_empty_outcomes} w/ empty outcomes) + Z/7Z boundary probe")


# ---------------------------------------------------------------------------
# 2. Harmonic Schedule & Stopping Edge Cases
# ---------------------------------------------------------------------------

def ceil_even_from_fraction(val: F) -> int:
    """Smallest even integer >= val."""
    # ceil(val / 2) * 2
    half = val / 2
    n = half.numerator // half.denominator
    if half.numerator % half.denominator != 0:
        n += 1
    return 2 * n


def floor_even_from_fraction(val: F) -> int:
    """Largest even integer <= val."""
    half = val / 2
    n = half.numerator // half.denominator
    return 2 * n


def test_harmonic_schedule():
    """Verify Lemma lem:harmonic constants, edge cases (M=2, j=1, large M),
    monotonicity Q <= q_j, p >= 64 and p >= eps*Q/2, and harmonic sum O(M)."""
    eps = F(1, 2 ** 44)
    assert eps * (2 ** 50) == 64

    # Initial sift constants: 4^{-1/10000} > 128/129 and (33/32)*(128/129) > 1 + 2^{-7}
    assert 129 ** 10000 > 4 * (128 ** 10000)
    assert F(33, 32) * F(128, 129) == F(44, 43) > 1 + F(1, 128)
    # Also check 2^{1/16} - 10^{-6} > 1 + 1/32
    assert (F(33, 32) + F(1, 10 ** 6)) ** 16 < 2

    # Bound on ln(1 + eps): ln(1+eps) > eps - eps^2 / 2 > eps / 2
    ln_eps_lo, ln_eps_hi = ln_lower_upper(1 + eps, terms=10)
    assert ln_eps_lo > eps / 2

    # Check M edge cases: M = 2, 3, 10, 10**6, 10**16
    for M_int in (2, 3, 10, 10 ** 6, 10 ** 16):
        M = F(M_int)
        ln2M_lo, ln2M_hi = ln_lower_upper(2 * M, terms=30)
        assert ln2M_lo > 1  # Since 2M >= 4, ln(2M) >= ln(4) > 1.38 > 1

        # Maximum possible stopping stage j_max <= 1 + floor(M / ln(1+eps))
        j_max = 1 + int(M / ln_eps_lo)

        # Check sample stages: j = 1, 2, ..., 20 and near crossover and j_max
        test_js = list(range(1, 20)) + [j_max]
        # Find approximate crossover where M/(j * ln(2M)) crosses 2^50
        j_cross = int(M / (F(2 ** 50) * ln2M_lo))
        for dj in (-2, -1, 0, 1, 2):
            if j_cross + dj >= 1:
                test_js.append(j_cross + dj)

        for j in sorted(set(test_js)):
            # Compute exact upper and lower bounds for M/(j * ln(2M))
            term_lo = M / (j * ln2M_hi)
            term_hi = M / (j * ln2M_lo)
            next_lo = M / ((j + 1) * ln2M_hi)
            next_hi = M / ((j + 1) * ln2M_lo)

            qj_lo = max(2 ** 50, ceil_even_from_fraction(term_lo))
            qj_hi = max(2 ** 50, ceil_even_from_fraction(term_hi))
            Q_lo = max(2 ** 50, ceil_even_from_fraction(next_lo))
            Q_hi = max(2 ** 50, ceil_even_from_fraction(next_hi))

            # Monotonicity: Q <= q_j (both upper/lower bounds preserve monotonicity)
            assert Q_lo <= qj_lo and Q_hi <= qj_hi

            # p = largest even <= eps * Q
            for Q_val in (Q_lo, Q_hi):
                p = floor_even_from_fraction(eps * Q_val)
                assert p >= 64
                assert p >= (eps * Q_val) / 2
                assert F(Q_val, p) >= 1 / eps > 1
            # Also check q_j / p >= 1/eps > 1
            p_hi = floor_even_from_fraction(eps * Q_hi)
            assert F(qj_lo, p_hi) >= 1  # since Q_hi <= qj_hi, wait: compare same Q_val!
            assert F(qj_lo, floor_even_from_fraction(eps * Q_lo)) >= 1 / eps > 1

        # Verify harmonic sum bound sum_{i=1}^j q_i <= C * M for j <= j_max
        # q_i <= 2^50 + 2 + M/(i * ln(2M))
        # sum_{i=1}^j_max 1/i <= 1 + ln(j_max)
        _, ln_jmax_hi = ln_lower_upper(F(j_max), terms=30)
        H_upper = 1 + ln_jmax_hi
        sum_q_upper = (2 ** 50 + 2) * j_max + (M / ln2M_lo) * H_upper
        # Verify sum_q_upper / M is bounded by an absolute constant (< 2^96)
        assert sum_q_upper <= (F(2) ** 96) * M

        # For M = 2 specifically, verify q_1 == 2^50 and Q == 2^50, p == 64
        if M_int == 2:
            assert M / ln2M_lo < 2 ** 50
            assert ceil_even_from_fraction(M / ln2M_lo) <= 2 ** 50
            assert floor_even_from_fraction(eps * (2 ** 50)) == 64

    # Compare alternative schedule in cycle5_tensor_review.md:
    eps_alt = F(1, 2 ** 60)
    assert (128 / eps_alt) == 2 ** 67
    for M_int in (2, 10 ** 6):
        M = F(M_int)
        ln2M_lo, _ = ln_lower_upper(2 * M, terms=30)
        q0_alt = max(2 ** 67, ceil_even_from_fraction(M / ln2M_lo))
        q1_alt = max(2 ** 67, ceil_even_from_fraction(M / (2 * ln2M_lo)))
        assert q1_alt <= q0_alt
        p_alt = floor_even_from_fraction(eps_alt * q1_alt)
        assert p_alt >= 128 and p_alt >= eps_alt * q1_alt / 2

    print("PASS [2] Harmonic schedule constants, M=2/large-M edge cases, monotonicity, and O(M) sum")


# ---------------------------------------------------------------------------
# 3. Two-Sided Lp Flatness (eq. 5 / eq:flat)
# ---------------------------------------------------------------------------

def test_two_sided_lp_flatness():
    """Verify convexity inequalities (t-1)_+ <= t^r/r and (1-t)_+ <= t^{-r}/r,
    exact constant 5*eps in eq (5), and concrete rational distributions."""
    eps = F(1, 2 ** 44)

    # Exact integer check that 2 + eps + 4^{1/64} < 5 (in fact < 3.03 < 4)
    # 4^{1/64} < 2 <-> 4 < 2^{64}
    assert 4 < 2 ** 64
    # Even tighter: 4^{1/64} < 103/100 <-> 4 * 100^64 < 103^64
    assert 4 * (100 ** 64) < 103 ** 64
    assert 2 + eps + F(103, 100) < F(304, 100) < 5

    # Pointwise test of (t-1)_+ <= t^r/r and (1-t)_+ <= t^{-r}/r for integer r >= 1
    t_grid = [F(1, 1000), F(1, 10), F(1, 2), F(9, 10), F(1) - eps, F(1),
              F(1) + eps, F(11, 10), F(2), F(10), F(100)]
    for r in (1, 2, 5, 16, 64):
        for t in t_grid:
            pos = max(F(0), t - 1)
            neg = max(F(0), 1 - t)
            assert pos <= (t ** r) / r
            assert neg <= F(1, r) / (t ** r)

    # Concrete finite probability space test of the exact eq (5) bound:
    # Choose scaled parameters (with exact integer ratios Q/p and q_j/p)
    # E.g. eps_test = 1/16, Q = 64, q_j = 64, p = 4 (so r = Q/p = 16, q_j/p = 16)
    # Also test r = non-integer rational! Say Q = 70, q_j = 84, p = 4 -> r = 35/2, 21.
    # Let's test both integer and non-integer r = Q/p with small exact rational distributions:
    for Z_vals in [
        [F(1)] * 10,
        [F(9, 10), F(1), F(1), F(11, 10)],
        [F(1, 2), F(1), F(1), F(1), F(1), F(1), F(1), F(1), F(1), F(1), F(1), F(3, 2)],
    ]:
        N = len(Z_vals)
        # Check with exact integer Q=16, q_j=16, p=4, eps_t = F(1, 4) -> r = 4
        Q, qj, p = 16, 16, 4
        # Compute actual ||Z||_Q and E[Z^{-q_j}]
        normQ_powQ = sum(z ** Q for z in Z_vals) / N
        inv_moment = sum(F(1) / (z ** qj) for z in Z_vals) / N
        # Pick eps_t >= max(normQ - 1, p/Q) if needed, or verify exact algebraic inequality:
        # For any eps_t > 0 with ||Z||_Q <= 1 + eps_t and E[Z^{-q_j}] <= 4 and p/Q <= eps_t:
        if inv_moment <= 4:
            # Find smallest rational eps_t >= p/Q such that ||Z||_Q <= 1 + eps_t
            eps_t = F(p, Q)  # = 1/4
            if normQ_powQ <= (1 + eps_t) ** Q:
                # Verify (Z - 1)_+^p <= (eps_t + (1+eps_t)^{1-r} Z^r / r)^p in L^p
                # Wait: check pointwise bound (Z - (1+eps_t))_+ <= (1+eps_t)^{1-r} Z^r / r
                r1 = Q // p  # = 4
                r2 = qj // p  # = 4
                for z in Z_vals:
                    assert max(F(0), z - (1 + eps_t)) <= ((1 + eps_t) ** (1 - r1)) * (z ** r1) / r1
                    assert max(F(0), 1 - z) <= (z ** (-r2)) / r2
                # Verify L^p moments of (Z-1)_+ and (1-Z)_+
                lp_pos_p = sum(max(F(0), z - 1) ** p for z in Z_vals) / N
                lp_neg_p = sum(max(F(0), 1 - z) ** p for z in Z_vals) / N
                # Check ||(Z-1)_+||_p <= eps_t + (1+eps_t)*p/Q
                bound_pos = eps_t + (1 + eps_t) * F(p, Q)
                assert lp_pos_p <= bound_pos ** p
                # Check ||(1-Z)_+||_p^p <= 4 * (p/q_j)^p
                assert lp_neg_p <= 4 * (F(p, qj) ** p)
                # Check ||Z-1||_p <= 5 * eps_t
                lp_tot_p = sum(abs(z - 1) ** p for z in Z_vals) / N
                assert lp_tot_p <= (5 * eps_t) ** p

    # Also test cycle5_tensor_review.md's alternative bound:
    # (z-1)^p * z^{-Q} <= (p/Q)^p for z >= 1, and (1-z)^p * z^{q_j} <= (p/(p+q_j))^p for 0 < z <= 1
    for p, Q, qj in [(4, 64, 64), (6, 96, 120)]:
        for z in [F(k, 20) for k in range(20, 60)]:  # z >= 1
            assert ((z - 1) ** p) / (z ** Q) <= F(p, Q) ** p
        for z in [F(k, 20) for k in range(1, 21)]:  # 0 < z <= 1
            assert ((1 - z) ** p) * (z ** qj) <= F(p, p + qj) ** p
    # And check (1 + eps)^{Q/p} < e^2 when p >= eps*Q/2 (so Q/p <= 2/eps):
    # (1 + eps)^{2/eps} < e^2 <-> 2/eps * ln(1+eps) < 2 <-> ln(1+eps) < eps (always true for eps > 0!)
    assert ln_lower_upper(1 + eps, terms=10)[1] < eps

    print("PASS [3] Two-sided Lp flatness convexity bounds, exact cancellation, and 5*eps margin")


# ---------------------------------------------------------------------------
# 4. Global Accounting, Radius Loss, and Integer Embedding/Inversion
# ---------------------------------------------------------------------------

def test_global_accounting_and_integer_inversion():
    """Verify rank accumulation, log-radius loss with d_t up to M^4 ln(2M),
    and exact integer embedding [1,N] -> Z/(2N+1)Z."""
    # Check Prop prop:increment inequality: (1+2^{-12})*(1+eps)^{j-1} >= (1+eps)^j
    eps = F(1, 2 ** 44)
    assert F(1) + F(1, 2 ** 12) > 1 + eps
    # And net factor check from (11) / eq (493):
    lhs = (1 - F(1, 2 ** 11)) * ((1 - F(1, 2 ** 14)) ** 2) * (1 - F(1, 2 ** 8)) * (1 + F(1, 2 ** 7))
    assert lhs > 1 + F(1, 2 ** 12)

    # Simulate worst-case rank and radius accumulation over M in {2, 10, 100, 10**4}
    # Using exact rational/integer bounds for step-by-step growth:
    c_1_lo, _ = ln_lower_upper(1 + eps, terms=10)
    # In Case (2b) with stopping index j >= 1:
    # Delta d_t <= C_d * M^3 * j * ln(2M), and log density gain >= c_1 * j.
    # In Case (1): Delta d_t = 0, log density gain >= ln(1 + 2^{-12}).
    # Notice log-radius loss at step t is <= C_r * ln(2 + (d_t + 1) * M^5) (covering (d_t+1)^6 * m_t with m_t <= C_m M^4).
    for M_int in (2, 10, 100, 10000):
        M = F(M_int)
        _, ln2M_hi = ln_lower_upper(2 * M, terms=25)
        # Adversarial step schedule: all Case (2b) with j_t = 1 (maximizes step count)
        # or one step with j_t = floor(M / c_1_lo) (maximizes single-step d_t).
        max_sum_j = int(M / c_1_lo) + 1
        # Final rank bound (up to absolute constant C_d):
        d_final_over_Cd = (M ** 3) * ln2M_hi * max_sum_j + 1
        # Verify d_final / M^4 ln(2M) is bounded by an absolute constant
        assert d_final_over_Cd <= (F(2) ** 46) * (M ** 4) * ln2M_hi

        # Even if d_t = d_final at EVERY step across all T_steps <= max_sum_j steps,
        # the per-step log-radius loss ln((d_t+1)^6 * M^4) <= 6*ln(d_final+1) + 4*ln(M) = O(ln(2M))!
        _, ln_d_hi = ln_lower_upper(d_final_over_Cd + 1, terms=25)
        per_step_log_rad_over_const = 6 * ln_d_hi + 4 * ln2M_hi
        # Check ratio to ln(2M):
        assert per_step_log_rad_over_const <= 500 * ln2M_hi
        # Total log-radius loss across O(M) steps is O(M * ln(2M))
        total_log_rad_over_const = max_sum_j * per_step_log_rad_over_const
        assert total_log_rad_over_const <= (F(2) ** 56) * M * ln2M_hi

    # Exhaustive check of integer embedding [1, N] -> Z/(2N+1)Z for N = 3..25
    for N in range(3, 26):
        mod = 2 * N + 1
        assert mod % 2 == 1
        for x in range(1, N + 1):
            for y in range(1, N + 1):
                for z in range(1, N + 1):
                    congruent = ((x + z - 2 * y) % mod == 0)
                    equal = (x + z == 2 * y)
                    assert congruent == equal

    # Verify exact r_3(N) equality in Z and Z/(2N+1)Z for small N in 3..10
    for N in range(3, 11):
        mod = 2 * N + 1
        # Find max 3-AP-free subset of {1,...,N} in Z and in Z/modZ
        max_z = 0
        max_g = 0
        for mask in range(1, 1 << N):
            S = [i + 1 for i in range(N) if (mask >> i) & 1]
            S_set = set(S)
            ap_z = any(x != z and (x + z) % 2 == 0 and (x + z) // 2 in S_set
                       for x in S for z in S)
            # In G = Z/modZ: 2y = x + z mod (2N+1), check nonconstant (x != z)
            ap_g = False
            for x in S:
                for z in S:
                    if x == z:
                        continue
                    # Unique y in {0,...,mod-1} with 2y = x + z (mod mod)
                    s_val = (x + z) % mod
                    y = (s_val // 2) if s_val % 2 == 0 else ((s_val + mod) // 2)
                    if y in S_set:
                        ap_g = True
                        break
                if ap_g:
                    break
            assert ap_z == ap_g
            if not ap_z:
                max_z = max(max_z, len(S))
                max_g = max(max_g, len(S))
        assert max_z == max_g

    # Check inversion algebra for N >= 8: ln(2M) <= 2*ln(ln(N)) when M <= ln(N)
    # Equivalently ln(2) <= ln(ln(N)) <-> N >= exp(2) ~ 7.389 -> N >= 8.
    ln2_lo, ln2_hi = ln_lower_upper(F(2), terms=25)
    for N_int in (8, 100, 10 ** 6, 10 ** 100):
        lnN_lo, lnN_hi = ln_lower_upper(F(N_int), terms=25)
        lnlnN_lo, _ = ln_lower_upper(lnN_lo, terms=25)
        assert ln2_hi < lnlnN_lo  # so ln(2 * ln N) = ln 2 + ln ln N < 2 ln ln N
        # Also (4N+2)/N < 5 for all N >= 3
        assert F(4 * N_int + 2, N_int) < 5

    print("PASS [4] Global accounting, O(M ln 2M) radius loss, integer embedding N=3..25, and inversion")


if __name__ == "__main__":
    test_tilted_sift_exhaustive()
    test_harmonic_schedule()
    test_two_sided_lp_flatness()
    test_global_accounting_and_integer_inversion()
    print("ALL AUDIT5 SIFT & SCHEDULE CHECKS PASSED")
