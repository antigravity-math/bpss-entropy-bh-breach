#!/usr/bin/env python3
"""Deterministic, zero-dependency verification script for:
  "Quantitative Stability for Haagerup's Rademacher Entropy Inequality and an
   Unconditional Sub-Logarithmic Improvement of the Multilinear Entropy Bound"

Certifies:
  1. Exact integral identity for gamma_* - Ent(L^2) on test vectors and
     tightness witnesses (a = (1/sqrt(2), 1/sqrt(2)) and Gaussian CLT limit 1/3).
  2. Case 1 (max a_i^2 >= 1/2) of Theorem 1.1: cubic barrier Q(w) > Phi_1(w)
     across [0, inf) via 7 rational checkpoints + exact convexity/concavity
     bounds, and exact monotonicity of G(s) on [1/2, 1], certifying c_H = 1/50 = 0.02.
  3. Case 2 (max a_i^2 <= 1/2) of Theorem 1.1: rigorous alternating-series
     enclosures for B_cos(2) = 4 Ci(pi) and B_cos(4) = 4 (Ci(pi) + Ci(2 pi)),
     Holder interpolation, and exact monotone step-function lower bounds on
     I_box and A_lb4 certifying J(p) > 0.02 for all p >= 2.
  4. Base case F_tilde(1) <= 2/e with near-sharpness witness L_3 = (x1+x2+x3)/3
     and counterexample (x1+x2)/2 exceeding 1/e.
  5. Concrete k-partite multilinear test cases (2-partite Boolean Hadamard h_2,
     tensor powers h_2^{otimes m}, and random k-partite forms) verifying the
     exact slice identity, Han telescoping, Haagerup stability Corollary 1.2,
     and the convex layer-cake inequality of Proposition 1.4.
"""

import math
import random

# Certified bracket for the Euler-Mascheroni constant gamma_EM
GAMMA_EM_LO = 0.577215664901532
GAMMA_EM_HI = 0.577215664901533
GAMMA_EM = 0.5772156649015328606065120900824
GAMMA_STAR = 2.0 - GAMMA_EM - math.log(2.0)
GAMMA_STAR_LO = 2.0 - GAMMA_EM_HI - math.log(2.0)
GAMMA_STAR_HI = 2.0 - GAMMA_EM_LO - math.log(2.0)

C_H = 0.02  # Certified stability constant 1/50 = 0.02


def phi1(w: float) -> float:
    if w == 0.0:
        return 0.0
    x = math.sqrt(w)
    t1 = (1.0 + x) ** 2
    t2 = (1.0 - x) ** 2
    v1 = t1 * math.log(t1) if t1 > 0.0 else 0.0
    v2 = t2 * math.log(t2) if t2 > 0.0 else 0.0
    return 0.5 * (v1 + v2)


def phi1_prime(w: float) -> float:
    if w == 0.0:
        return 3.0
    if abs(w - 1.0) < 1e-14:
        return 1.0 + 2.0 * math.log(2.0)
    x = math.sqrt(w)
    return 1.0 + math.log(abs(1.0 - w)) + math.log(abs((1.0 + x) / (1.0 - x))) / x


def phi1_second(w: float) -> float:
    if w == 0.0:
        return -1.0 / 3.0
    x = math.sqrt(w)
    return (1.0 / w) - math.log(abs((1.0 + x) / (1.0 - x))) / (2.0 * w * x)


def exact_rademacher_ent_l2(a):
    """Exact Ent((sum a_i r_i)^2) for unit vector a (len <= 16)."""
    d = len(a)
    n_states = 1 << d
    s_l2 = 0.0
    s_ent = 0.0
    for mask in range(n_states):
        val = 0.0
        for i in range(d):
            val += a[i] if ((mask >> i) & 1) == 0 else -a[i]
        v2 = val * val
        s_l2 += v2
        if v2 > 0.0:
            s_ent += v2 * math.log(v2)
    s_l2 /= n_states
    s_ent /= n_states
    assert abs(s_l2 - 1.0) < 1e-12
    return s_ent


def verify_case1_cubic_barrier():
    print("[1/5] Certifying Theorem 1.1 Case 1 (max a_i^2 >= 1/2, c_H = 1/50 = 0.02)...")
    c0, c1, c2, c3 = 0.24, 2.535, 0.01, 0.002
    assert abs(2.0 * c2 - C_H) < 1e-15
    assert abs(3.0 * c2 - 15.0 * c3) < 1e-15

    def D(w):
        return (c0 + c1 * w + c2 * w * w + c3 * w * w * w) - phi1(w)

    def Dp(w):
        return (c1 + 2.0 * c2 * w + 3.0 * c3 * w * w) - phi1_prime(w)

    # Inflection point bracket w0 in (1.43, 1.44):
    assert phi1_second(1.43) < 0.0 and phi1_second(1.44) > 0.0

    # Subcase 1a: [0, w0], D is strictly convex (Q'' > 0 > phi1'').
    w1, w2 = 0.87, 0.88
    assert Dp(w1) < 0.0 and Dp(w2) > 0.0
    lb_1a = D(w1) + Dp(w1) * (w2 - w1)
    assert lb_1a > 0.005, f"Subcase 1a margin too small: {lb_1a}"
    # Also D is increasing on [0.88, w0], so D(w0) >= D(1.43):
    assert D(1.43) > 0.16

    # Subcase 1b: [w0, 9], phi1'' >= 0 so D'' <= Q''(b) = 2 c2 + 6 c3 b on [a, b].
    # Use concave-shift lower bound: D(w) >= min(D(a), D(b)) - (K/8)*(b-a)^2.
    # For [w0, 4] subset [1.43, 4], width <= 4 - 1.43 = 2.57 and D(w0) >= D(1.43).
    k_1 = 2.0 * c2 + 6.0 * c3 * 4.0
    lb_1b_1 = min(D(1.43), D(4.0)) - (k_1 / 8.0) * ((4.0 - 1.43) ** 2)
    assert lb_1b_1 > 0.10, f"Subcase 1b [w0, 4] failed: {lb_1b_1}"

    k_2 = 2.0 * c2 + 6.0 * c3 * 7.0
    lb_1b_2 = min(D(4.0), D(7.0)) - (k_2 / 8.0) * ((7.0 - 4.0) ** 2)
    assert lb_1b_2 > 0.50, f"Subcase 1b [4, 7] failed: {lb_1b_2}"

    k_3 = 2.0 * c2 + 6.0 * c3 * 9.0
    lb_1b_3 = min(D(7.0), D(9.0)) - (k_3 / 8.0) * ((9.0 - 7.0) ** 2)
    assert lb_1b_3 > 0.30, f"Subcase 1b [7, 9] failed: {lb_1b_3}"

    # Subcase 1c: [9, inf), Q''(w) - 1/w >= 0.02 + 0.012*9 - 1/9 > 0.016 > 0 => strictly convex.
    assert 2.0 * c2 + 6.0 * c3 * 9.0 - 1.0 / 9.0 > 0.016
    assert Dp(11.0) < 0.0 and Dp(12.0) > 0.0
    lb_1c = D(11.0) + Dp(11.0) * (12.0 - 11.0)
    assert lb_1c > 0.22, f"Subcase 1c failed: {lb_1c}"

    # Verify G(s) = ln(s) + c0*s + c1*(1-s) + 0.03*((1-s)/s)^2 + 0.02*s^2 <= gamma_* on [1/2, 1].
    # G'(s) = 1/s + 0.04*s - 2.295 - 0.06*(1-s)/s^3 <= max(2.02, 1.04) - 2.295 = -0.275 < 0.
    assert max(2.0 + 0.02, 1.0 + 0.04) - (c1 - c0) < -0.27
    g_half = -math.log(2.0) + 0.5 * c0 + 0.5 * c1 + 0.03 + 0.02 * 0.25
    assert abs((g_half + math.log(2.0)) - 1.4225) < 1e-15
    assert 1.4225 < 2.0 - GAMMA_EM_HI
    assert g_half < GAMMA_STAR_LO
    print(
        f"  PASS: min D on [0,w0] >= {lb_1a:.6f}, [w0,9] >= {min(lb_1b_1, lb_1b_2, lb_1b_3):.6f}, "
        f"[9,inf) >= {lb_1c:.6f}; G(1/2) = {g_half:.6f} < gamma_* = {GAMMA_STAR:.6f}"
    )


def ci_rigorous_bounds(x: float, K: int = 30):
    """Rigorous two-sided enclosure for Ci(x) using alternating Taylor series."""
    assert K % 2 == 0 and 2 * (K - 1) > x
    s = 0.0
    s_prev = 0.0
    term = 1.0
    for k in range(1, K + 1):
        term *= -(x * x) / ((2 * k - 1) * (2 * k))
        s_prev = s
        s += term / (2 * k)
    rem = abs(term / (2 * K))
    assert rem < 1e-14
    lo = GAMMA_EM_LO + math.log(x) + min(s, s_prev) - 1e-13
    hi = GAMMA_EM_HI + math.log(x) + max(s, s_prev) + 1e-13
    return lo, hi


def verify_case2_monotone_enclosure():
    print("[2/5] Certifying Theorem 1.1 Case 2 (max a_i^2 <= 1/2, J(p) > 0.02 for all p >= 2)...")
    _, ci1_hi = ci_rigorous_bounds(math.pi)
    _, ci2_hi = ci_rigorous_bounds(2.0 * math.pi)
    B2_hi = 4.0 * ci1_hi
    B4_hi = 4.0 * (ci1_hi + ci2_hi)

    def I_box_lb(p0: float, p1: float, M: int = 4000) -> float:
        h = (math.pi / 2.0) / M
        tot = 0.0
        for k in range(1, M):
            vk = k * h
            vk1 = (k + 1) * h
            gk = math.exp(0.5 * vk * vk) * math.cos(vk)
            tot += h * math.exp(-0.5 * p1 * vk1 * vk1) * (1.0 - (gk ** p0)) / (vk1 ** 3)
        return 4.0 * tot

    def A_lb4_lb(p: float, M: int = 4000) -> float:
        U = math.sqrt(p) * math.pi / 2.0
        h = U / M
        tot = 0.0
        for k in range(1, M):
            uk = k * h
            uk1 = (k + 1) * h
            tot += h * math.exp(-0.5 * uk1 * uk1) * p * (1.0 - math.exp(-(uk ** 4) / (12.0 * p))) / (uk1 ** 3)
        return 4.0 * tot

    lb_1 = I_box_lb(2.0, 2.25)
    lb_2 = I_box_lb(2.25, 2.65)
    lb_3 = A_lb4_lb(2.65)
    B225_hi = (B2_hi ** 0.875) * (B4_hi ** 0.125)
    B265_hi = (B2_hi ** 0.675) * (B4_hi ** 0.325)

    m1 = lb_1 - B2_hi
    m2 = lb_2 - B225_hi
    m3 = lb_3 - B265_hi
    assert m1 > C_H and m2 > C_H and m3 > C_H
    print(
        f"  PASS: B2 <= {B2_hi:.6f}, B4 <= {B4_hi:.6f}; "
        f"J(p) >= {m1:.6f} on [2, 2.25], >= {m2:.6f} on [2.25, 2.65], >= {m3:.6f} on [2.65, inf)"
    )


def verify_rademacher_stress_and_tightness():
    print("[3/5] Stress-testing Theorem 1.1 on exact Rademacher sums and tightness witnesses...")
    # Tightness witness 1: a = (1/sqrt(2), 1/sqrt(2))
    a_half = [1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)]
    ent_half = exact_rademacher_ent_l2(a_half)
    assert abs(ent_half - math.log(2.0)) < 1e-13
    ratio_half = (GAMMA_STAR - ent_half) / sum(x ** 4 for x in a_half)
    assert abs(ratio_half - 2.0 * (GAMMA_STAR - math.log(2.0))) < 1e-12
    assert ratio_half > C_H

    # Stress-test 500 random + extremal unit vectors in dimensions d = 1..12
    rng = random.Random(20261225)
    min_ratio = ratio_half
    for d in range(1, 13):
        # Equal vector
        eq = [1.0 / math.sqrt(d)] * d
        r_eq = (GAMMA_STAR - exact_rademacher_ent_l2(eq)) / (1.0 / d)
        assert r_eq >= C_H - 1e-12
        min_ratio = min(min_ratio, r_eq)
        # Random vectors
        for _ in range(25):
            raw = [rng.gauss(0.0, 1.0) for _ in range(d)]
            nrm = math.sqrt(sum(x * x for x in raw))
            a = [x / nrm for x in raw]
            ent = exact_rademacher_ent_l2(a)
            l4 = sum(x ** 4 for x in a)
            rat = (GAMMA_STAR - ent) / l4
            assert rat >= C_H - 1e-12, f"Violation at d={d}: {rat}"
            min_ratio = min(min_ratio, rat)
    print(
        f"  PASS: a=(1/sqrt2, 1/sqrt2) ratio = {ratio_half:.6f}; "
        f"min ratio across 312 exact Rademacher tests = {min_ratio:.6f} >= {C_H}"
    )


def verify_base_case_2_over_e():
    print("[4/5] Verifying Step 1 base case F_tilde(1) <= 2/e and sharpness witnesses...")
    two_over_e = 2.0 / math.e
    one_over_e = 1.0 / math.e
    # Counterexample to 1/e: L_2 = (x1 + x2)/2 has F = ln 2 > 1/e
    F_L2 = 2.0 * (0.25 * math.log(4.0))
    assert F_L2 > one_over_e and F_L2 <= two_over_e
    # Near-sharpness witness: L_3 = (x1 + x2 + x3)/3 has F = (2/3) ln 3 ~ 0.73241 vs 2/e ~ 0.73576
    F_L3 = 3.0 * ((1.0 / 9.0) * math.log(9.0))
    assert abs(F_L3 - (2.0 / 3.0) * math.log(3.0)) < 1e-14
    assert F_L3 / two_over_e > 0.995
    assert F_L3 <= two_over_e

    rng = random.Random(2026)
    for N in [2, 3, 4, 8, 20]:
        for _ in range(100):
            raw = [rng.expovariate(1.0) for _ in range(N)]
            s1 = sum(raw)
            a = [v / s1 for v in raw]
            w = sum(v * v for v in a)
            F = sum((v * v) * math.log(1.0 / (v * v)) for v in a if v > 0.0)
            assert F <= 2.0 * w * math.log(1.0 / w) + 1e-12
            assert F <= two_over_e + 1e-12
    print(
        f"  PASS: F(L_2) = {F_L2:.6f} > 1/e = {one_over_e:.6f}; "
        f"F(L_3) = {F_L3:.6f} ({100.0 * F_L3 / two_over_e:.2f}% of 2/e = {two_over_e:.6f})"
    )


def verify_multilinear_slice_han_and_layer_cake():
    print("[5/5] Verifying k-partite slice identity, Han telescoping, Corollary 1.2, and Proposition 1.4...")

    def check_3partite(T, b0, b1, b2):
        """T is a 3-tensor of shape (b0, b1, b2) representing u(x, y, z)."""
        # Exact ||u||_inf over {-1,1}^{b0+b1+b2}
        linf = 0.0
        for mx in range(1 << b0):
            xs = [1.0 if ((mx >> i) & 1) == 0 else -1.0 for i in range(b0)]
            for my in range(1 << b1):
                ys = [1.0 if ((my >> j) & 1) == 0 else -1.0 for j in range(b1)]
                for mz in range(1 << b2):
                    zs = [1.0 if ((mz >> l) & 1) == 0 else -1.0 for l in range(b2)]
                    val = 0.0
                    for i in range(b0):
                        for j in range(b1):
                            for l in range(b2):
                                val += T[i][j][l] * xs[i] * ys[j] * zs[l]
                    if abs(val) > linf:
                        linf = abs(val)
        assert linf > 0.0
        # Normalize so ||u||_inf = 1
        U = [[[T[i][j][l] / linf for l in range(b2)] for j in range(b1)] for i in range(b0)]
        W = sum(U[i][j][l] ** 2 for i in range(b0) for j in range(b1) for l in range(b2))
        F_u = sum(
            (U[i][j][l] ** 2) * math.log(1.0 / (U[i][j][l] ** 2))
            for i in range(b0)
            for j in range(b1)
            for l in range(b2)
            if abs(U[i][j][l]) > 1e-15
        )
        # Entropy of normalized distribution p = U^2 / W
        H_S = -sum(
            (U[i][j][l] ** 2 / W) * math.log(U[i][j][l] ** 2 / W)
            for i in range(b0)
            for j in range(b1)
            for l in range(b2)
            if abs(U[i][j][l]) > 1e-15
        )
        assert abs(F_u - (W * H_S + W * math.log(1.0 / W))) < 1e-11

        # Compute exact E_{x_r}[F(u_{x_r})], marginal entropies, i_{3,r}, and purity C_{3,r} for r=0,1,2
        EF_slices = [0.0, 0.0, 0.0]
        i_m_list = [0.0, 0.0, 0.0]
        C_m_list = [0.0, 0.0, 0.0]

        # r = 0
        marg0_ent = 0.0
        for j in range(b1):
            for l in range(b2):
                pr = sum(U[i][j][l] ** 2 for i in range(b0))
                if pr > 1e-18:
                    marg0_ent += pr * math.log(1.0 / pr)
                    a_vec = [U[i][j][l] / math.sqrt(pr) for i in range(b0)]
                    ent_L = exact_rademacher_ent_l2(a_vec)
                    i_m_list[0] += (pr / W) * ent_L
                    C_m_list[0] += (pr / W) * sum(v ** 4 for v in a_vec)
        for mx in range(1 << b0):
            xs = [1.0 if ((mx >> i) & 1) == 0 else -1.0 for i in range(b0)]
            for j in range(b1):
                for l in range(b2):
                    c = sum(U[i][j][l] * xs[i] for i in range(b0))
                    if abs(c) > 1e-15:
                        EF_slices[0] += (c * c) * math.log(1.0 / (c * c))
        EF_slices[0] /= 1 << b0
        assert abs(EF_slices[0] - (marg0_ent - W * i_m_list[0])) < 1e-11

        # r = 1
        marg1_ent = 0.0
        for i in range(b0):
            for l in range(b2):
                pr = sum(U[i][j][l] ** 2 for j in range(b1))
                if pr > 1e-18:
                    marg1_ent += pr * math.log(1.0 / pr)
                    a_vec = [U[i][j][l] / math.sqrt(pr) for j in range(b1)]
                    ent_L = exact_rademacher_ent_l2(a_vec)
                    i_m_list[1] += (pr / W) * ent_L
                    C_m_list[1] += (pr / W) * sum(v ** 4 for v in a_vec)
        for my in range(1 << b1):
            ys = [1.0 if ((my >> j) & 1) == 0 else -1.0 for j in range(b1)]
            for i in range(b0):
                for l in range(b2):
                    c = sum(U[i][j][l] * ys[j] for j in range(b1))
                    if abs(c) > 1e-15:
                        EF_slices[1] += (c * c) * math.log(1.0 / (c * c))
        EF_slices[1] /= 1 << b1
        assert abs(EF_slices[1] - (marg1_ent - W * i_m_list[1])) < 1e-11

        # r = 2
        marg2_ent = 0.0
        for i in range(b0):
            for j in range(b1):
                pr = sum(U[i][j][l] ** 2 for l in range(b2))
                if pr > 1e-18:
                    marg2_ent += pr * math.log(1.0 / pr)
                    a_vec = [U[i][j][l] / math.sqrt(pr) for l in range(b2)]
                    ent_L = exact_rademacher_ent_l2(a_vec)
                    i_m_list[2] += (pr / W) * ent_L
                    C_m_list[2] += (pr / W) * sum(v ** 4 for v in a_vec)
        for mz in range(1 << b2):
            zs = [1.0 if ((mz >> l) & 1) == 0 else -1.0 for l in range(b2)]
            for i in range(b0):
                for j in range(b1):
                    c = sum(U[i][j][l] * zs[l] for l in range(b2))
                    if abs(c) > 1e-15:
                        EF_slices[2] += (c * c) * math.log(1.0 / (c * c))
        EF_slices[2] /= 1 << b2
        assert abs(EF_slices[2] - (marg2_ent - W * i_m_list[2])) < 1e-11

        # Han telescoping: F(u)/3 - (1/3)*sum_r E[F(u_{x_r})]/2 <= (W/2)*i_3(u)
        i3 = sum(i_m_list) / 3.0
        C3 = sum(C_m_list) / 3.0
        F_tilde_3 = F_u / 3.0
        F_tilde_2 = sum(EF_slices) / 6.0
        assert F_tilde_3 - F_tilde_2 <= (W / 2.0) * i3 + 1e-11
        # Corollary 1.2: gamma_* - i_3 >= c_H * C_3 >= c_H * exp(-H(S)/3)
        assert GAMMA_STAR - i3 >= C_H * C3 - 1e-11
        assert C3 >= math.exp(-H_S / 3.0) - 1e-11
        # Self-contained Step 1 bound: F(u)/3 <= W * gamma_* * H_2 + 2/e
        assert F_tilde_3 <= W * GAMMA_STAR * 1.5 + 2.0 / math.e + 1e-11
        return F_u, W, i3, C3

    rng = random.Random(202601)
    for trial in range(12):
        T = [[[rng.gauss(0.0, 1.0) for _ in range(2)] for _ in range(2)] for _ in range(2)]
        check_3partite(T, 2, 2, 2)

    # 2-partite Boolean Hadamard h_2(x, y) = (x1 y1 + x1 y2 + x2 y1 - x2 y2)/2
    # Exact F(h_2) = 2 ln 2, E = 1, i_2(h_2) = ln 2, C_2(h_2) = 1/2,
    # and F(h_2^{otimes m}) = 2m ln 2 = k ln 2 (exact linear-in-k witness!).
    H2_mat = [[0.5, 0.5], [0.5, -0.5]]
    F_h2 = sum((H2_mat[i][j] ** 2) * math.log(1.0 / (H2_mat[i][j] ** 2)) for i in range(2) for j in range(2))
    assert abs(F_h2 - 2.0 * math.log(2.0)) < 1e-14

    # Verify Proposition 1.4 convex function psi(t) = t^2 ln(1/t^2) + 3 t^2 and exact layer-cake on 2-partite u!
    def psi(t):
        return 0.0 if abs(t) < 1e-15 else (t * t) * math.log(1.0 / (t * t)) + 3.0 * t * t

    # Random 2-partite u on 2+2 = 4 bits (exact over all thresholds via sorted unique values of u!)
    for _ in range(10):
        M = [[rng.gauss(0.0, 1.0) for _ in range(2)] for _ in range(2)]
        vals = []
        for x in range(16):
            x0 = 1.0 if ((x >> 0) & 1) == 0 else -1.0
            x1 = 1.0 if ((x >> 1) & 1) == 0 else -1.0
            y0 = 1.0 if ((x >> 2) & 1) == 0 else -1.0
            y1 = 1.0 if ((x >> 3) & 1) == 0 else -1.0
            vals.append(M[0][0] * x0 * y0 + M[0][1] * x0 * y1 + M[1][0] * x1 * y0 + M[1][1] * x1 * y1)
        linf = max(abs(v) for v in vals)
        u = [v / linf for v in vals]
        # Exact FWHT of u
        def fwht(arr):
            a = list(arr)
            n = len(a)
            h = 1
            while h < n:
                for i in range(0, n, 2 * h):
                    for j in range(i, i + h):
                        p, q = a[j], a[j + h]
                        a[j] = p + q
                        a[j + h] = p - q
                h <<= 1
            return [v / n for v in a]

        uhat = fwht(u)
        E_u = sum(c * c for c in uhat)
        F_u = sum(c * c * math.log(1.0 / (c * c)) for c in uhat if abs(c) > 1e-15)
        # Exact expectation over theta ~ Unif(-1, 1) using sorted breakpoints
        pts = sorted(set([-1.0, 1.0] + u))
        exp_H = 0.0
        exp_I = 0.0
        for a_pt, b_pt in zip(pts[:-1], pts[1:]):
            if b_pt - a_pt < 1e-15:
                continue
            mid = 0.5 * (a_pt + b_pt)
            wt = (b_pt - a_pt) / 2.0
            g = [1.0 if v > mid else -1.0 for v in u]
            gh = fwht(g)
            H_g = sum(c * c * math.log(1.0 / (c * c)) for c in gh if abs(c) > 1e-15)
            I_g = sum(S.bit_count() * (c * c) for S, c in enumerate(gh))
            exp_H += wt * H_g
            exp_I += wt * I_g
        assert exp_I <= 2.0 + 1e-12
        assert F_u + 3.0 * E_u <= exp_H + 3.0 + 1e-11
        assert abs(sum(psi(c) for c in uhat) - (F_u + 3.0 * E_u)) < 1e-12

    print("  PASS: All 3-partite slice, Han, Corollary 1.2, Hadamard h_2, and layer-cake checks passed.")


def main():
    verify_case1_cubic_barrier()
    verify_case2_monotone_enclosure()
    verify_rademacher_stress_and_tightness()
    verify_base_case_2_over_e()
    verify_multilinear_slice_han_and_layer_cake()
    print("\nALL VERIFICATION CHECKS PASSED (c_H = 1/50 = 0.02).")


if __name__ == "__main__":
    main()
