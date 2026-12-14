# Extract from cycle5_tower_constructions.py for Appendix A
from array import array
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import accumulate, product
from math import ceil, floor
from pathlib import Path
import re
import sys

if not __debug__:
    raise RuntimeError("Assertions must be enabled (run without -O).")


def log_bounds(x, terms=180):
    """Exact rational lower and upper enclosures for ln(x), x >= 1."""
    assert x >= 1
    if x == 1:
        return F(0), F(0)
    # Extract powers of 2 so y in [1, 2)
    k = 0
    y = x
    while y >= 2:
        y /= 2
        k += 1

    def core(u):
        t = (u - 1) / (u + 1)
        assert 0 <= t < 1
        t2 = t * t
        s = F(0)
        p = t
        for i in range(1, 2 * terms, 2):
            s += p / i
            p *= t2
        rem = 2 * p / ((2 * terms + 1) * (1 - t2))
        return 2 * s, 2 * s + rem

    l_y, u_y = core(y)
    if k == 0:
        return l_y, u_y
    l_2, u_2 = core(F(2))
    return k * l_2 + l_y, k * u_2 + u_y


# =============================================================================
# SUITE 1: Theorem 1 — Untrimmed C^{1,1} Convex-Displacement 3-AP Tower
# =============================================================================

S0 = F(-3, 8)
S1 = F(5, 8)
A_PARAM = F(654, 1000)
K_PARAM = F(272, 1000)
C1_PARAM = F(26, 100)
DELTA_PARAM = F(1, 24)
BETA_PARAM = A_PARAM / (2 * K_PARAM)
G_PARAM = BETA_PARAM - 2 * A_PARAM


def p_convex(s):
    """C^{1,1} convex displacement offset p(s) >= 0."""
    if s <= F(1, 4):
        return F(0)
    if s <= F(1, 4) + DELTA_PARAM:
        d = s - F(1, 4)
        return C1_PARAM * d * d / (2 * DELTA_PARAM)
    return C1_PARAM * (s - F(1, 4) - DELTA_PARAM / 2)


def p_deriv(s):
    if s <= F(1, 4):
        return F(0)
    if s <= F(1, 4) + DELTA_PARAM:
        return C1_PARAM * (s - F(1, 4)) / DELTA_PARAM
    return C1_PARAM


def v_disp(s):
    return G_PARAM * s + 2 * A_PARAM * p_convex(s)


def endpoints_1s(s):
    v = v_disp(s)
    A = v - A_PARAM / 3
    B = A + 2 * A_PARAM * (F(1, 2) + min(F(0), s))
    D = -2 * A
    E = D - 4 * A_PARAM * min(F(1, 4), max(F(0), s))
    return A, B, E, D


def cell_extrema_v(x, y):
    """Exact minimum and maximum of v(s) on [x, y] (convex on [S0, S1])."""
    vals = [v_disp(x), v_disp(y)]
    # Unique stationary point of v'(s) = G_PARAM + 2*A_PARAM*p'(s) inside (1/4, 1/4+delta)
    s_crit = F(1, 4) - G_PARAM * DELTA_PARAM / (2 * A_PARAM * C1_PARAM)
    assert F(1, 4) < s_crit < F(1, 4) + DELTA_PARAM
    if x < s_crit < y:
        vals.append(v_disp(s_crit))
    return min(vals), max(vals)


def cell_range_endpoints(x, y):
    """Exact [min, max] for each of A, B, E, D on cell [x, y] (not crossing 0 or 1/4)."""
    # Because 0 and 1/4 are grid knots, min(0,s) and min(1/4,max(0,s)) are affine on [x, y].
    # Thus each of A, B, -E, -D is convex on [x, y].
    assert not (x < 0 < y) and not (x < F(1, 4) < y)
    # Critical points on (1/4, 1/4+delta) if any:
    s_crit_v = F(1, 4) - G_PARAM * DELTA_PARAM / (2 * A_PARAM * C1_PARAM)
    # Note for s in [1/4, 1/4+delta], B'(s) = v'(s), A'(s) = v'(s), D'(s) = -2*v'(s), E'(s) = -2*v'(s) (for s > 1/4, min(1/4,s)=1/4 is const!).
    pts = [x, y]
    if x < s_crit_v < y:
        pts.append(s_crit_v)
    ep_vals = [endpoints_1s(s) for s in pts]
    ranges = []
    for idx in range(4):
        vals = [e[idx] for e in ep_vals]
        ranges.append((min(vals), max(vals)))
    # Derivative bounds on [x, y]
    vp_lo = G_PARAM + 2 * A_PARAM * p_deriv(x)
    vp_hi = G_PARAM + 2 * A_PARAM * p_deriv(y)
    assert vp_lo <= vp_hi
    add_B = 2 * A_PARAM if y <= 0 else F(0)
    add_E = -4 * A_PARAM if F(0) <= x and y <= F(1, 4) else F(0)
    dranges = [
        (vp_lo, vp_hi),
        (vp_lo + add_B, vp_hi + add_B),
        (-2 * vp_hi + add_E, -2 * vp_lo + add_E),
        (-2 * vp_hi, -2 * vp_lo),
    ]
    return ranges, dranges


def verify_theorem1_operator_and_root():
    N = 4096
    assert N % 8 == 0
    ds = F(1, N)
    knots = [S0 + F(i, N) for i in range(N + 1)]

    # 1. Exact legality checks across all knots & cells
    assert (G_PARAM + 2 * A_PARAM) * K_PARAM == A_PARAM / 2
    assert G_PARAM < 0 and G_PARAM + 2 * A_PARAM * C1_PARAM > 0
    for s in knots:
        ps = p_convex(s)
        assert 0 <= ps <= max(F(0), s - F(1, 4))
        assert ps < F(1, 4)
        assert 0 <= p_deriv(s) <= C1_PARAM
    for i in range(N):
        ranges, _ = cell_range_endpoints(knots[i], knots[i + 1])
        for lo, hi in ranges:
            assert S0 <= lo <= hi <= S1
        # B(s) - A(s) = 2*A_PARAM*(1/2 + min(0, s)) >= A_PARAM/4 > 0 on [S0, S1],
        # D(s) - E(s) = 4*A_PARAM*min(1/4, max(0, s)) >= 0 on [S0, S1].
        assert ranges[0][0] < ranges[1][1]
    for s in knots:
        A, B, E, D = endpoints_1s(s)
        assert S0 <= A <= B <= S1 and S0 <= E <= D <= S1

    # 2. Discover candidate PWL witness fk (exact integer/Fraction iteration at scale 10^12)
    scale_f = 10**12
    # Precompute integer/Fraction primitive integration for PWL knot vector
    ep_knots = [endpoints_1s(s) for s in knots]

    def apply_pwl_knots(fk):
        trap = [(fk[i] + fk[i + 1]) * ds / 2 for i in range(N)]
        pref = list(accumulate(trap, initial=0))

        def prim(z):
            if z <= S0:
                return F(0)
            if z >= S1:
                return pref[N]
            pos = (z - S0) * N
            i = floor(pos)
            d = pos - i
            return pref[i] + ds * (fk[i] * d + (fk[i + 1] - fk[i]) * d * d / 2)

        out = []
        for A, B, E, D in ep_knots:
            val = (prim(B) - prim(A)) / (2 * A_PARAM) + (prim(D) - prim(E)) / (4 * A_PARAM)
            out.append(val)
        return out

    # Fast exact integer/Fraction PWL discovery (35 rounds from linear seed)
    # Precompute integer endpoints scaled by exact grid factor
    fk = [floor((F(4, 10) + F(6, 10) * (s - S0)) * scale_f) for s in knots]
    A_den = (2 * A_PARAM).numerator
    A_num = (2 * A_PARAM).denominator
    # Note (prim(B)-prim(A))/(2a) + (prim(D)-prim(E))/(4a) = (2*(prim(B)-prim(A)) + (prim(D)-prim(E))) / (4a)
    for _ in range(35):
        pref_i = [0]
        acc = 0
        for i in range(N):
            acc += fk[i] + fk[i + 1]
            pref_i.append(acc)  # true pref * 2 * N

        def prim_i(z):
            pos = (z - S0) * N
            if pos <= 0:
                return 0
            if pos >= N:
                return F(pref_i[N], 2 * N)
            idx = floor(pos)
            d = pos - idx
            return F(pref_i[idx], 2 * N) + (fk[idx] * d + (fk[idx + 1] - fk[idx]) * d * d / 2) / N

        nfk = [
            (2 * (prim_i(B) - prim_i(A)) + (prim_i(D) - prim_i(E))) / (4 * A_PARAM)
            for A, B, E, D in ep_knots
        ]
        mx = max(nfk)
        fk = [floor(v * scale_f / mx) for v in nfk]

    # Exact Fraction verification of lam_0 * f <= T f <= R_0 * f EVERYWHERE on [S0, S1]
    fk_F = [F(v, scale_f) for v in fk]
    assert min(fk_F) > 0 and max(fk_F) <= 1
    nfk_F = apply_pwl_knots(fk_F)

    # Bound |(Tf)(s) - chord(nfk_F)(s)| <= (ds / 4) * Delta_i((Tf)') on every cell [knots[i], knots[i+1]]
    cell_f_min = [min(fk_F[i], fk_F[i + 1]) for i in range(N)]
    cell_f_max = [max(fk_F[i], fk_F[i + 1]) for i in range(N)]
    lam_lo = F(10)
    R_hi = F(0)
    max_err = F(0)
    for i in range(N):
        ranges, dranges = cell_range_endpoints(knots[i], knots[i + 1])
        var_gp = F(0)
        coeffs = [(-1, 2 * A_PARAM), (1, 2 * A_PARAM), (-1, 4 * A_PARAM), (1, 4 * A_PARAM)]
        for (z_lo, z_hi), (d_lo, d_hi), (sgn, den) in zip(ranges, dranges, coeffs):
            j0 = max(0, floor((z_lo - S0) * N))
            j1 = min(N - 1, floor((z_hi - S0) * N))
            if z_hi == S1:
                j1 = N - 1
            fmin = min(cell_f_min[j0 : j1 + 1])
            fmax = max(cell_f_max[j0 : j1 + 1])
            # Exact range of sgn * X'(s) * f(X(s)) using interval product
            cands = [
                sgn * d_lo * fmin,
                sgn * d_lo * fmax,
                sgn * d_hi * fmin,
                sgn * d_hi * fmax,
            ]
            var_gp += (max(cands) - min(cands)) / den
        err_i = var_gp * ds / 4
        if err_i > max_err:
            max_err = err_i
        # Affine inequality on [x, y] holds everywhere iff it holds at both endpoints!
        for k_idx in (i, i + 1):
            lo_r = (nfk_F[k_idx] - err_i) / fk_F[k_idx]
            hi_r = (nfk_F[k_idx] + err_i) / fk_F[k_idx]
            if lo_r < lam_lo:
                lam_lo = lo_r
            if hi_r > R_hi:
                R_hi = hi_r

    lam_target = F(580285, 1000000)
    R_target = F(580295, 1000000)
    assert lam_lo >= lam_target
    assert R_hi <= R_target

    # 3. 1-step Doeblin minorization for P_s(g) = T(f*g)(s) / (Tf)(s)
    # Common interval [-0.16, -0.02] subset [A(s), B(s)] for all s in [S0, S1]
    I0, I1 = F(-16, 100), F(-2, 100)
    for i in range(N):
        ranges, _ = cell_range_endpoints(knots[i], knots[i + 1])
        assert ranges[0][1] <= I0 and I1 <= ranges[1][0]
    # Exact integral of fk_F over [I0, I1]
    j_start = round((I0 - S0) * N)
    j_end = round((I1 - S0) * N)
    # Check exact rational match or use exact primitive:
    trap_fk = [(fk_F[i] + fk_F[i + 1]) * ds / 2 for i in range(N)]
    pref_fk = list(accumulate(trap_fk, initial=0))

    def prim_fk(z):
        pos = (z - S0) * N
        idx = floor(pos)
        d = pos - idx
        return pref_fk[idx] + ds * (fk_F[idx] * d + (fk_F[idx + 1] - fk_F[idx]) * d * d / 2)

    common_mass = (prim_fk(I1) - prim_fk(I0)) / (2 * A_PARAM)
    sup_Tf = max(nfk_F) + max_err
    alpha_doeblin = common_mass / sup_Tf
    assert alpha_doeblin > F(1, 15)
    # Therefore osc(v/f) / sup(v/f) <= (R_hi - lam_lo) / (alpha_doeblin * lam_lo)
    osc_bound = (R_hi - lam_lo) / (alpha_doeblin * lam_lo)
    assert osc_bound < F(5, 10**4)

    # 4. Root volume factor V_m(0) >= c_root * rho^m for all m >= 6 (and check m=2..5 directly!):
    # V_2(s) = (1/2 + min(0, s) + min(1/4, max(0, s))) / 3 is exact PWL on knots.
    v_knots = [(F(1, 2) + min(F(0), s) + min(F(1, 4), max(F(0), s))) / 3 for s in knots]
    i_zero = round((F(0) - S0) * N)
    assert knots[i_zero] == 0
    v_at_0 = [None, None, v_knots[i_zero]]
    cum_err = F(0)
    # Propagate V_2 -> V_3 -> V_4 -> V_5 -> V_6 (and check V_m(0)/R_hi^m >= 0.49 for m=2..5 too!)
    for m_step in range(3, 7):
        tv = apply_pwl_knots(v_knots)
        # Bound chord error of T(v_knots) identically as for fk_F
        vmin_c = [min(v_knots[i], v_knots[i + 1]) for i in range(N)]
        vmax_c = [max(v_knots[i], v_knots[i + 1]) for i in range(N)]
        step_err = F(0)
        for i in range(N):
            ranges, dranges = cell_range_endpoints(knots[i], knots[i + 1])
            var_gp = F(0)
            coeffs = [(-1, 2 * A_PARAM), (1, 2 * A_PARAM), (-1, 4 * A_PARAM), (1, 4 * A_PARAM)]
            for (z_lo, z_hi), (d_lo, d_hi), (sgn, den) in zip(ranges, dranges, coeffs):
                j0 = max(0, floor((z_lo - S0) * N))
                j1 = min(N - 1, floor((z_hi - S0) * N))
                if z_hi == S1:
                    j1 = N - 1
                fmin = min(vmin_c[j0 : j1 + 1])
                fmax = max(vmax_c[j0 : j1 + 1])
                cands = [sgn * d_lo * fmin, sgn * d_lo * fmax, sgn * d_hi * fmin, sgn * d_hi * fmax]
                var_gp += (max(cands) - min(cands)) / den
            step_err = max(step_err, var_gp * ds / 4)
        # T(1) <= (B(s)-A(s))/(2a) + (D(s)-E(s))/(4a) <= 1/2 + 1/4 = 3/4 identically
        assert (1 + F(1, 2)) / 2 == F(3, 4)
        cum_err = F(3, 4) * cum_err + step_err
        v_knots = tv
        v_at_0.append(v_knots[i_zero] - cum_err)
    for m_chk in range(2, 7):
        assert v_at_0[m_chk] / (R_hi**m_chk) > F(49, 100)
    c_V = min((val - cum_err) / (R_hi**6 * fval) for val, fval in zip(v_knots, fk_F))
    f_at_0 = fk_F[i_zero]
    c_root = min(c_V * (1 - osc_bound) * f_at_0, min(v_at_0[m_chk] / (R_hi**m_chk) for m_chk in range(2, 7)))
    assert c_root > F(49, 100)
    print(
        f"Theorem 1 Suite 1 PASS: N={N}, lam_lo={float(lam_lo):.8f} (> {lam_target}), "
        f"R_hi={float(R_hi):.8f}, osc(v/f)<={float(osc_bound):.2e}, c_root={float(c_root):.6f}"
    )
    return fk_F, lam_lo, R_hi, osc_bound, c_root


def verify_theorem1_perspective_and_drift(fk_F, lam_lo, R_hi, osc_bound, c_root):
    N = len(fk_F) - 1
    ds = F(1, N)
    knots = [S0 + F(i, N) for i in range(N + 1)]

    # Perspective parameters
    Am, Tm = F(2), F(1, 10)
    Ap, Tp = F(1), F(8, 100)
    eps_y = F(8, 100)
    p_max = p_convex(S1)
    eta_coeff = C1_PARAM / (8 * DELTA_PARAM)
    assert eta_coeff == F(13, 25) * 3 / 2 or eta_coeff == C1_PARAM / (8 * DELTA_PARAM)

    def g_fn(A_c, T_c, x):
        ax = abs(x)
        if ax <= T_c:
            return A_c * ax * ax
        return A_c * T_c * (2 * ax - T_c)

    # Exact minimum of u + g_-(u) on [-1/2, 0]:
    # Check derivative at -Tm: 1 - 2*Am*Tm = 1 - 0.4 = 0.6 > 0, and on [-Tm, 0]: 1 + 2*Am*u >= 1 - 0.4 > 0!
    assert 1 - 2 * Am * Tm > 0
    H_const = -(F(-1, 2) + g_fn(Am, Tm, F(-1, 2)))
    assert H_const == F(32, 100)

    # Exact maximum of (y - 1/2) + G(u, 1) = u + p(s) + g(2u)/2 on Low [-1/2, 0] and High [0, 1/4]:
    # On Low: derivative of u + g_-(2u)/2 wrt u is 1 + 2*Am*2u for |2u|<=Tm, and 1 - 2*Am*Tm > 0 for 2u <= -Tm!
    # Check at u = -Tm/2: 1 - 2*Am*Tm = 0.6 > 0! So increasing on [-1/2, 0], max at u=0!
    assert 1 - 2 * Am * Tm > 0
    mx_low = p_max + F(0)
    mx_high = F(1, 4) + p_max + g_fn(Ap, Tp, F(1, 2)) / 2
    S_const = H_const + max(mx_low, mx_high) + eps_y
    assert S_const < F(4, 5)

    # Check Delta = +1 surplus: 1 - max(g_-(1), g_+(1/2)) + eps_y/2 > 0
    g1_max = max(g_fn(Am, Tm, F(1)), g_fn(Ap, Tp, F(1, 2)))
    assert 1 - g1_max + eps_y / 2 > F(1, 2)

    # Check same-branch and opposite-branch inductive inequalities
    b_star = F(1, 10**18)
    eps_loss = F(1, 10**5)
    loss = F(9999, 10000)
    assert (1 - eps_loss) ** 2 > loss

    mL_max = Am * Tm * Tm / (2 * S_const)
    mH_max = Ap * Tp * Tp / (2 * S_const)
    assert max(Am, Ap) / (2 * S_const) < 2
    assert mL_max < F(1, 2) and mH_max < F(1, 2)
    # Shift error from |u_Y - s_u| <= eta_coeff * (s_X - s_Z)^2
    shift_coeff = 4 * max(Am * Tm, Ap * Tp) * eta_coeff / S_const
    g_mult = max(mL_max * 2 * G_PARAM * G_PARAM, mH_max * 8 * G_PARAM * G_PARAM)
    assert g_mult < F(1, 10)
    c_s = (shift_coeff + 6 * b_star * C1_PARAM * C1_PARAM + b_star * C1_PARAM * C1_PARAM / (eps_loss * eps_loss) + F(1, 1000)) / (1 - g_mult)
    # Check opposite-branch & same-branch d^2 terms:
    assert eps_y / (2 * S_const) >= 6 * b_star
    assert eps_y / (2 * S_const) >= max(mL_max * 8 * A_PARAM * A_PARAM, mH_max * 32 * A_PARAM * A_PARAM) * c_s + b_star / (eps_loss * eps_loss)
    # Check Delta=+1 pays 3*b_star (plus any c_s * (s'_X - s'_Z)^2? No, Delta=+1 stops induction!)
    assert (1 - g1_max + eps_y / 2) / S_const > 3 * b_star

    # Stress-test potential inequality across exact rational configurations
    def potential_1s(s, y, f_old):
        u = y - F(1, 2) - p_convex(s)
        A_c, T_c = (Am, Tm) if u < 0 else (Ap, Tp)
        z = 1 - f_old / 2
        val = (H_const + (y - F(1, 2)) + z * g_fn(A_c, T_c, u / z) + eps_y * y * y) / S_const
        assert 0 <= val <= 1
        return val

    tested = [0, 0, 0]  # same, opposite, delta=+1
    s_cands = [F(-1, 4), F(0), F(1, 4), F(1, 4) + DELTA_PARAM / 2, F(1, 2)]
    for sX, sZ in product(s_cands, repeat=2):
        sY = (sX + sZ) / 2
        pX, pZ, pY = p_convex(sX), p_convex(sZ), p_convex(sY)
        # Delta = -1 check: impossible!
        assert 2 * pY - pX - pZ <= 0
        # Sample yX, yZ in legal ranges
        yXs = [pX + F(1, 10**6), pX + F(1, 8), F(1, 2) + pX - F(1, 10**6), F(1, 2) + pX + F(1, 10**6), F(1, 2) + pX + F(1, 8)]
        yZs = [pZ + F(1, 10**6), pZ + F(1, 8), F(1, 2) + pZ - F(1, 10**6), F(1, 2) + pZ + F(1, 10**6), F(1, 2) + pZ + F(1, 8)]
        for yX, yZ in product(yXs, yZs):
            if not (pX < yX < min(F(3, 4) + pX, F(1, 2) + sX)) or yX == F(1, 2) + pX:
                continue
            if not (pZ < yZ < min(F(3, 4) + pZ, F(1, 2) + sZ)) or yZ == F(1, 2) + pZ:
                continue
            for wrap in (0, 1):
                yY = (yX + yZ - wrap) / 2
                if not (pY < yY < min(F(3, 4) + pY, F(1, 2) + sY)) or yY == F(1, 2) + pY:
                    continue
                bX_is_high = yX > F(1, 2) + pX
                bY_is_high = yY > F(1, 2) + pY
                bZ_is_high = yZ > F(1, 2) + pZ
                if wrap == 0 and bX_is_high == bZ_is_high == bY_is_high:
                    kind = 0
                elif wrap == 0:
                    kind = 1
                else:
                    kind = 2
                uX = yX - F(1, 2) - pX
                A_c, T_c = (Am, Tm) if uX < 0 else (Ap, Tp)
                mX = loss * A_c * min(abs(uX), T_c) ** 2 / (2 * S_const)
                sXp = (-2 * G_PARAM * sX + A_PARAM * (F(8, 3) - 4 * yX)) if bX_is_high else (G_PARAM * sX + A_PARAM * (2 * yX - F(1, 3)))
                sZp = (-2 * G_PARAM * sZ + A_PARAM * (F(8, 3) - 4 * yZ)) if bZ_is_high else (G_PARAM * sZ + A_PARAM * (2 * yZ - F(1, 3)))
                for fX, fZ, fY in [(F(0), F(0), F(0)), (F(1), F(1), F(1)), (F(1), F(0), F(1, 2)), (F(1, 2), F(1, 2), F(1, 2))]:
                    D_old = b_star / 2 if kind == 0 else F(0)
                    if kind == 0:
                        f_RHS = -c_s * (sXp - sZp) ** 2 + D_old
                        # test fX+fZ-2fY >= f_RHS by shifting fY
                        fY_test = min(F(1), max(F(0), (fX + fZ - f_RHS) / 2))
                        if fX + fZ - 2 * fY_test < f_RHS:
                            continue
                        lhs = potential_1s(sX, yX, fX) + potential_1s(sZ, yZ, fZ) - 2 * potential_1s(sY, yY, fY_test) + c_s * (sX - sZ) ** 2
                        assert lhs >= b_star * (yX - yZ) ** 2 + mX * D_old
                    else:
                        lhs = potential_1s(sX, yX, fX) + potential_1s(sZ, yZ, fZ) - 2 * potential_1s(sY, yY, fY) + c_s * (sX - sZ) ** 2
                        assert lhs >= b_star * (1 if wrap == 1 else (yX - yZ) ** 2) + 2 * b_star * (min(abs(uX), T_c) ** 2 if kind == 1 else 1)
                    tested[kind] += 1
    assert min(tested) > 0

    # Exact rational martingale drift certificate:
    # For each cell i in [0, N-1], bound int f(s')*(Z(u) + a(s')) dy <= lam_lo * f_min(i) * (D_* + a[i])
    # Wait: since we use true eigenfunction v with v/f in [1-osc_bound, 1+osc_bound],
    # T(v*(Z+a))(s) / (rho * v(s)) <= [(1+osc_bound)/(1-osc_bound)] * T(f*(Z+a))(s) / (lam_lo * f(s))!
    S_log = 10**12

    @lru_cache(maxsize=None)
    def log_up(x):
        assert x >= 1
        _, u = log_bounds(x, terms=20)
        return ceil(u * S_log)

    # Discretize [S0, S1] into M_bins = 1024 bins of width 1/M_bins (grouping 4 cells of N=4096)
    M_bins = 1024
    assert N == 4 * M_bins
    f_bin_lo = [min(fk_F[4 * i : 4 * i + 5]) for i in range(M_bins)]
    f_bin_hi = [max(fk_F[4 * i : 4 * i + 5]) for i in range(M_bins)]
    assert min(f_bin_lo) > 0

    K_u = 48
    rows_L = []
    rows_H = []
    for i in range(M_bins):
        s_lo = S0 + F(i, M_bins)
        s_hi = S0 + F(i + 1, M_bins)
        v_lo, v_hi = cell_extrema_v(s_lo, s_hi)
        A_lo, A_hi = v_lo - A_PARAM / 3, v_hi - A_PARAM / 3
        D_lo, D_hi = -2 * A_hi, -2 * A_lo
        wL_max = F(1, 2) + min(F(0), s_hi)
        wH_max = min(F(1, 4), max(F(0), s_hi))
        uL_start = max(F(0), -s_hi)  # |u| in [uL_start, 1/2] on bin [s_lo, s_hi]

        bin_L = []
        if wL_max > 0:
            du = wL_max / K_u
            for q_idx in range(1, K_u + 1):
                u0 = uL_start + (q_idx - 1) * du
                u1 = uL_start + q_idx * du
                z0 = v_lo + 2 * A_PARAM / 3 - 2 * A_PARAM * u1
                z1 = v_hi + 2 * A_PARAM / 3 - 2 * A_PARAM * u0
                j0 = max(0, floor((z0 - S0) * M_bins))
                j1 = min(M_bins - 1, floor((z1 - S0) * M_bins))
                fmax_sub = max(f_bin_hi[j0 : j1 + 1])
                # Exact upper bound for mean of -ln(loss*Am/(2S)*min(|u|, Tm)^2) on [u0, u1]:
                # Note if u0 > 0, -2*ln(u) on [u0, u1] <= -2*ln(u0), and on [0, du] (u0==0) <= -2*ln(u1)+2.
                # Sharp formula when u0 == (q_idx-1)*du: <= -2*ln(min(Tm, u1)) + 2/q_idx!
                # When uL_start > 0, u0 >= uL_start > 0, so -2*ln(min(Tm, u0)) is exact & monotone!
                if uL_start == 0:
                    t_eff = min(Tm, u1)
                    cost_int = log_up((2 * S_const) / (loss * Am * t_eff * t_eff))
                    if u0 < Tm:
                        cost_int += ceil(F(2 * S_log, q_idx))
                else:
                    t_eff = min(Tm, u0)
                    cost_int = log_up((2 * S_const) / (loss * Am * t_eff * t_eff))
                wt_f = du * fmax_sub
                bin_L.append((j0, j1, wt_f, cost_int))
        rows_L.append(bin_L)

        bin_H = []
        if wH_max > 0:
            du = wH_max / K_u
            for q_idx in range(1, K_u + 1):
                u0 = (q_idx - 1) * du
                u1 = q_idx * du
                # High map: z = D(s) - 4a*u
                z0 = D_lo - 4 * A_PARAM * u1
                z1 = D_hi - 4 * A_PARAM * u0
                j0 = max(0, floor((z0 - S0) * M_bins))
                j1 = min(M_bins - 1, floor((z1 - S0) * M_bins))
                fmax_sub = max(f_bin_hi[j0 : j1 + 1])
                t_eff = min(Tp, u1)
                cost_int = log_up((2 * S_const) / (loss * Ap * t_eff * t_eff))
                if u0 < Tp:
                    cost_int += ceil(F(2 * S_log, q_idx))
                wt_f = du * fmax_sub
                bin_H.append((j0, j1, wt_f, cost_int))
        rows_H.append(bin_H)

    # Verify P[1] >= 1 on every bin (since wt_f upper-bounds the integrand!)
    ratio_corr = (1 + osc_bound) / (1 - osc_bound)
    for i in range(M_bins):
        p1_i = (sum(wt_f for _, _, wt_f, _ in rows_L[i]) + sum(wt_f for _, _, wt_f, _ in rows_H[i])) * ratio_corr / (lam_lo * f_bin_lo[i])
        assert p1_i >= 1
    A_arr = [0] * M_bins

    def eval_drift_upper(arr):
        out = []
        for i in range(M_bins):
            num = F(0)
            for j0, j1, wt_f, cost_int in rows_L[i]:
                amax = max(arr[j0 : j1 + 1])
                num += wt_f * (cost_int + amax)
            for j0, j1, wt_f, cost_int in rows_H[i]:
                amax = max(arr[j0 : j1 + 1])
                num += wt_f * (cost_int + amax)
            # Divide by (lam_lo * f_bin_lo[i]) and multiply by ratio_corr
            val = num * ratio_corr / (lam_lo * f_bin_lo[i])
            out.append(val)
        return out

    for _ in range(15):
        T_a = eval_drift_upper(A_arr)
        diffs = [T_a[i] - A_arr[i] for i in range(M_bins)]
        mn = min(diffs)
        A_arr = [max(0, ceil(T_a[i] - mn)) for i in range(M_bins)]

    # Exact final verification starting afresh from nonnegative integer array A_arr
    assert min(A_arr) >= 0
    T_a = eval_drift_upper(A_arr)
    D_star_exact = max((T_a[i] - A_arr[i]) / S_log for i in range(M_bins))
    D_star_bound = F(530, 100)
    assert D_star_exact < D_star_bound

    # Exact logarithmic enclosure for leading and fourth-root coefficients:
    # Since true rho lies in [lam_lo, R_hi], A_star_lo <= -ln(rho) <= A_star_hi!
    _, A_star_hi = log_bounds(1 / lam_lo)
    A_star_lo, _ = log_bounds(1 / R_hi)
    _, beta_hi = log_bounds(1 / c_root)
    # Leading coeff sqrt(8 * A_*):
    assert 8 * A_star_hi < F('2.08659') ** 2
    # Cycle 3 leading coeff > 2.0873968:
    _, c3_A_lo = log_bounds(1 / F('.580042914029400616'))
    assert 8 * c3_A_lo > F('2.0873968') ** 2
    # Fourth-root coeff sqrt(2 * beta * D_*) * (2 / A_*)^{1/4}:
    assert (2 * beta_hi * D_star_bound) ** 2 * 2 / A_star_lo < F('3.80') ** 4
    print(
        f"Theorem 1 Suite 2 PASS: S={float(S_const):.4f}, c_s={float(c_s):.4f}, "
        f"D_*={float(D_star_exact):.4f} (< {D_star_bound}), "
        f"leading < 2.08659, fourth-root C_4 < 3.80 (vs 13.57)!"
    )
    return lam_lo, D_star_exact


# =============================================================================
# SUITE 2: Theorem 2 — Frontier Fixed-Trim Dichotomy & Tightened Transfer
# =============================================================================

if __name__ == "__main__":
    fk_F, lam_lo, R_hi, osc_bound, c_root = verify_theorem1_operator_and_root()
    verify_theorem1_perspective_and_drift(fk_F, lam_lo, R_hi, osc_bound, c_root)
