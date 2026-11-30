"""Outward-rounded interval verification replay for the corrected DynEscGap-SZero R2.

Certifies with outward-rounded interval arithmetic (mpmath.iv) and closed-form
constants (zero unvalidated quadrature on the proof path):
1. Analytic Step 1 (n >= 30) tail bounds and Step 2 (q >= 400) tail bounds.
2. All finite-core (0 <= n <= 29) box-invariance, entry, positivity, and
   weighted-contraction inequalities for the idealized S=0 map T_infty^(c)
   on the overlapping intervals J_1 = [0.100, 0.116], J_2 = [0.114, 0.186],
   J_3 = [0.184, inf), including rigorous analytic upper bounds on the q >= 400 tail.
3. The 8-mode Rayleigh witness certified lower bound underline(mu)_8 > 1 at
   c_lo = 0.100 after 16 interval-map refinements of box J_1.
4. Closed-form Schur upper-bound check at c_hi = 0.30 (and sharp check at 0.18).
5. Outside the proof: finite-j full-model float64 width and Rayleigh estimates,
   with no certification of width convergence, eigenpair convergence or crossing.
   Uses the dispersion a_disp = H / (2 m) (main-R2.tex:63).
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import mpmath as mp
from mpmath.libmp import fzero, round_ceiling, round_floor, to_str
import numpy as np

Ivm = Any
mp.mp.dps = 50
mp.iv.dps = 50

Q_CUTOFF = 400
N_CORE = 30
STR_DIGITS = 40
BETA = mp.iv.mpf("0.02")
HEAD_FACTOR = mp.iv.mpf("1.15")


def weight(q: int, x_q: Ivm) -> Ivm:
    base = 1 / x_q + BETA / mp.iv.sqrt(x_q)
    return HEAD_FACTOR * base if q == 0 else base


def iv_min(a: Ivm, b: Ivm) -> Ivm:
    return mp.iv.mpf([min(a.a, b.a), min(a.b, b.b)])


def iv_max(a: Ivm, b: Ivm) -> Ivm:
    return mp.iv.mpf([max(a.a, b.a), max(a.b, b.b)])


def iv_to_dict(x: Ivm, digits: int = STR_DIGITS) -> dict[str, str]:
    lo_mpf, hi_mpf = x._mpi_
    lo_s = "0.0" if lo_mpf == fzero else to_str(lo_mpf, digits, rnd=round_floor)
    hi_s = "0.0" if hi_mpf == fzero else to_str(hi_mpf, digits, rnd=round_ceiling)
    # Sanity verify string enclosures contain the interval
    assert mp.iv.mpf(lo_s).b <= x.a, f"lo string rounding violation: {lo_s} vs {x.a}"
    assert mp.iv.mpf(hi_s).a >= x.b, f"hi string rounding violation: {hi_s} vs {x.b}"
    return {"lo": lo_s, "hi": hi_s}


def compute_constants() -> dict[str, Ivm]:
    pi = mp.iv.pi
    sq2 = mp.iv.sqrt(2)
    log_1p_sq2 = mp.iv.log(1 + sq2)
    I_J = pi / sq2
    A1_plus = (pi - 2 * log_1p_sq2) / (2 * sq2)
    A1_minus = (pi + 2 * log_1p_sq2) / (2 * sq2)
    I_abs = 1 + log_1p_sq2 / sq2
    a = 1 / mp.iv.sqrt(3)
    b = mp.iv.sqrt((5 + 4 * sq2) / 7)

    def primitive(v: Ivm) -> Ivm:
        # Integral from 0 to v of sqrt(s)*(1-s**2)/(1+s**2)**2.
        r = mp.iv.sqrt(v)
        integral_plus = (
            sq2 * mp.iv.atan2(sq2 * r, 1 - v)
            - mp.iv.log((v + sq2 * r + 1) / (v - sq2 * r + 1)) / sq2
        ) / 2
        return v * r / (1 + v * v) - integral_plus / 2

    I_env = I_abs + (1 / mp.iv.sqrt(a) - 1 / mp.iv.sqrt(b)) / 4 - (
        2 * primitive(mp.iv.mpf(1)) - primitive(a) - primitive(b)
    )
    kappa_1 = (A1_minus + 1) / (2 * I_J)
    return {
        "I_J": I_J,
        "A1_plus": A1_plus,
        "A1_minus": A1_minus,
        "I_abs": I_abs,
        "kappa_1": kappa_1,
        "I_env": I_env,
        "I_env_majorant": mp.iv.mpf(5) / 3,
    }


def alpha_c(c: Ivm) -> Ivm:
    pi = mp.iv.pi
    return mp.iv.mpf(1) / (4 * mp.iv.sqrt(2) * (pi * mp.iv.sqrt(pi)) * (c * mp.iv.sqrt(c)))


def g_max(L: Ivm, U: Ivm, csts: dict[str, Ivm]) -> Ivm:
    return ((csts["A1_plus"] - 1) * mp.iv.sqrt(L) + (csts["A1_minus"] + 1) * mp.iv.sqrt(U)) / csts["I_J"]


def g_min(L: Ivm, U: Ivm, csts: dict[str, Ivm]) -> Ivm:
    assert L.b < U.a, f"g_min requires L < U strictly; got L={L}, U={U}"
    s = mp.iv.sqrt(mp.iv.sqrt(L / U))
    assert s.b < 1, f"s=(L/U)^(1/4) must be < 1; got {s}"
    sq2 = mp.iv.sqrt(2)
    F_sum = sq2 * mp.iv.atan2(sq2 * s, 1 - s * s)
    F_diff = mp.iv.log((s * s + sq2 * s + 1) / (s * s - sq2 * s + 1)) / sq2
    int_m = (F_sum + F_diff) / 2
    int_p = (F_sum - F_diff) / 2
    return (mp.iv.sqrt(U) * int_p + mp.iv.sqrt(L) * int_m) / csts["I_J"]


def build_box(
    L_head: list[str], U_head: list[str], C_U_str: str, Q: int = Q_CUTOFF
) -> tuple[list[Ivm], list[Ivm], Ivm]:
    C_U = mp.iv.mpf(C_U_str)
    L = [mp.iv.mpf(v) for v in L_head] + [mp.iv.mpf(1) for _ in range(len(L_head), Q)]
    U = [mp.iv.mpf(v) for v in U_head] + [1 + C_U / mp.iv.sqrt(2 * q + 1) for q in range(len(U_head), Q)]
    return L, U, C_U


def M_entry(n: int, q: int) -> Ivm:
    if n == q:
        return -mp.iv.mpf(1) / mp.iv.mpf((2 * n + 1) ** 2)
    return mp.iv.mpf(1) / mp.iv.mpf((n - q) ** 2) - mp.iv.mpf(1) / mp.iv.mpf((n + q + 1) ** 2)


def verify_step1_tail(csts: dict[str, Ivm]) -> dict[str, Any]:
    """Interval-certify the analytic Step 1 (n >= 30) tail bounds in PROOF-R2."""
    # Lower bound at n >= 30: M_{n,n+1} >= 1 - 62^{-2}, g_min(1, 1 + 5.6/sqrt(63))
    M_np1_min = 1 - mp.iv.mpf(1) / mp.iv.mpf(62 * 62)
    gmin_63 = g_min(mp.iv.mpf(1), 1 + mp.iv.mpf("5.6") / mp.iv.sqrt(63), csts)
    pos_coeff = M_np1_min * gmin_63
    neg_bound = (1 + csts["kappa_1"] * mp.iv.mpf("5.6") / mp.iv.sqrt(61)) / (61 * mp.iv.sqrt(61))
    pos_margin_61 = pos_coeff * mp.iv.sqrt(61) - neg_bound

    # Upper bound at n = 30 on J1 (C_U = 5.6, c = 0.100) and J3 (C_U = 2.6, c = 0.184)
    q_le3_max = mp.iv.mpf(0)
    for L_h, U_h in [
        (["1.10", "2.02", "1.92", "1.82"], ["4.16", "3.88", "3.48", "3.18"]),
        (["1.01", "1.48", "1.44", "1.38"], ["3.40", "3.25", "2.98", "2.78"]),
        (["1.00", "1.00", "1.00", "1.00"], ["2.15", "2.20", "2.10", "2.00"]),
    ]:
        for q in range(4):
            val = mp.iv.sqrt(2 * q + 1) * g_max(mp.iv.mpf(L_h[q]), mp.iv.mpf(U_h[q]), csts)
            q_le3_max = iv_max(q_le3_max, val)

    pi2_over_3 = (mp.iv.pi * mp.iv.pi) / 3
    a_0100 = alpha_c(mp.iv.mpf("0.100"))
    a_0184 = alpha_c(mp.iv.mpf("0.184"))
    sq61 = mp.iv.sqrt(61)
    upper_J1 = a_0100 * (
        pi2_over_3
        + mp.iv.mpf(1) / 30
        + (2 * mp.iv.sqrt(2)) / mp.iv.sqrt(30 * 61)
        + (pi2_over_3 * csts["kappa_1"] * mp.iv.mpf("5.6")) / sq61
        + mp.iv.mpf(44) / (27 * 27 * sq61)
    )
    upper_J3 = a_0184 * (
        pi2_over_3
        + mp.iv.mpf(1) / 30
        + (2 * mp.iv.sqrt(2)) / mp.iv.sqrt(30 * 61)
        + (pi2_over_3 * csts["kappa_1"] * mp.iv.mpf("2.6")) / sq61
        + mp.iv.mpf(44) / (27 * 27 * sq61)
    )

    # Lipschitz bound at n >= 30
    beta = BETA
    lip_off = (mp.iv.sqrt(2) + 1) * (mp.iv.pi * mp.iv.pi / 6) / sq61 + mp.iv.mpf(4) / 29
    lip_diag = (mp.iv.mpf(1) / 61 + beta / sq61) / (61 * sq61)
    lip_head = (HEAD_FACTOR - 1) * (1 + beta) / (30 * 30)
    theta_30 = a_0100 * (csts["I_env_majorant"] / csts["I_J"]) * (
        lip_off + beta * pi2_over_3 + lip_diag + lip_head
    ) / (1 + beta * sq61)

    # Step 2 q >= 400 tail bound for 0 <= n <= 29
    d0m1 = mp.iv.mpf(Q_CUTOFF - N_CORE)  # 370
    step2_tail_J1 = (4 * mp.iv.sqrt(2) / 3) / (d0m1 * mp.iv.sqrt(d0m1)) + csts["kappa_1"] * mp.iv.mpf("5.6") / (d0m1 * d0m1)

    return {
        "M_n_np1_min": iv_to_dict(M_np1_min),
        "step1_pos_coeff": iv_to_dict(pos_coeff),
        "step1_neg_bound": iv_to_dict(neg_bound),
        "step1_pos_margin_n30": iv_to_dict(pos_margin_61),
        "q_le3_sqrt_xq_gmax_bound": iv_to_dict(q_le3_max),
        "step1_upper_coeff_J1": iv_to_dict(upper_J1),
        "step1_upper_margin_J1": iv_to_dict(mp.iv.mpf("5.6") - upper_J1),
        "step1_upper_coeff_J3": iv_to_dict(upper_J3),
        "step1_upper_margin_J3": iv_to_dict(mp.iv.mpf("2.6") - upper_J3),
        "step1_theta_n30_bound": iv_to_dict(theta_30),
        "step2_tail_J1_bound": iv_to_dict(step2_tail_J1),
    }


def verify_box(
    name: str,
    c_lo_str: str,
    c_hi_str: str | None,
    L_head: list[str],
    U_head: list[str],
    C_U_str: str,
    csts: dict[str, Ivm],
) -> tuple[dict[str, Any], dict[str, Ivm]]:
    c_lo = mp.iv.mpf(c_lo_str)
    a_lo = alpha_c(c_lo)
    a_hi = alpha_c(mp.iv.mpf(c_hi_str)) if c_hi_str is not None else mp.iv.mpf(0)
    beta = BETA

    L, U, C_U = build_box(L_head, U_head, C_U_str, Q_CUTOFF)
    gmin = [g_min(L[q], U[q], csts) for q in range(Q_CUTOFF)]
    gmax = [g_max(L[q], U[q], csts) for q in range(Q_CUTOFF)]

    d0m1 = mp.iv.mpf(Q_CUTOFF - (N_CORE - 1) - 1)  # 370
    tail_sum_dm52 = (4 * mp.iv.sqrt(2) / 3) / (d0m1 * mp.iv.sqrt(d0m1))
    tail_sum_dm3 = mp.iv.mpf(1) / (d0m1 * d0m1)

    min_delta_bracket: Ivm | None = None
    min_Tmin_minus_L: Ivm | None = None
    min_U_minus_Tmax: Ivm | None = None
    min_Z1_minus_L: Ivm | None = None
    min_U_minus_Z1: Ivm | None = None
    max_theta: Ivm | None = None

    for n in range(N_CORE):
        x_n = mp.iv.mpf(2 * n + 1)
        w_n = weight(n, x_n)

        pos_min = mp.iv.mpf(0)
        pos_max = mp.iv.mpf(0)
        pos_Z1 = mp.iv.mpf(0)
        lip_sum = mp.iv.mpf(0)

        for q in range(Q_CUTOFF):
            x_q = mp.iv.mpf(2 * q + 1)
            M_nq = M_entry(n, q)
            w_q = weight(q, x_q)
            abs_M_nq = (mp.iv.mpf(1) / x_n**2) if q == n else M_nq
            lip_sum += abs_M_nq * mp.iv.sqrt(x_q) * w_q / mp.iv.sqrt(L[q])
            if q == n:
                continue
            pos_min += M_nq * mp.iv.sqrt(x_q) * gmin[q]
            pos_max += M_nq * mp.iv.sqrt(x_q) * gmax[q]
            pos_Z1 += M_nq * mp.iv.sqrt(x_q)

        tail_upper_pos = x_n * (tail_sum_dm52 + csts["kappa_1"] * C_U * tail_sum_dm3)
        tail_upper_Z1 = x_n * tail_sum_dm52
        tail_lip_weight = (1 / mp.iv.sqrt(2 * Q_CUTOFF + 1) + beta) * x_n * tail_sum_dm52
        neg_max = (1 / (x_n * x_n)) * mp.iv.sqrt(x_n) * gmax[n]
        neg_min = (1 / (x_n * x_n)) * mp.iv.sqrt(x_n) * gmin[n]
        neg_Z1 = (1 / (x_n * x_n)) * mp.iv.sqrt(x_n)

        bracket_min = (pos_min - neg_max) / x_n
        bracket_max = (pos_max + tail_upper_pos - neg_min) / x_n
        bracket_Z1_lo = (pos_Z1 - neg_Z1) / x_n
        bracket_Z1_hi = (pos_Z1 + tail_upper_Z1 - neg_Z1) / x_n

        Tmin_n = 1 + a_hi * bracket_min
        Tmax_n = 1 + a_lo * bracket_max
        Z1_lo_n = 1 + a_hi * bracket_Z1_lo
        Z1_hi_n = 1 + a_lo * bracket_Z1_hi

        theta_n = (a_lo * csts["I_env_majorant"] / csts["I_J"]) * (lip_sum + tail_lip_weight) / (x_n * w_n)

        d_t_l = Tmin_n - L[n]
        d_u_t = U[n] - Tmax_n
        d_z_l = Z1_lo_n - L[n]
        d_u_z = U[n] - Z1_hi_n

        min_delta_bracket = bracket_min if min_delta_bracket is None else iv_min(min_delta_bracket, bracket_min)
        min_Tmin_minus_L = d_t_l if min_Tmin_minus_L is None else iv_min(min_Tmin_minus_L, d_t_l)
        min_U_minus_Tmax = d_u_t if min_U_minus_Tmax is None else iv_min(min_U_minus_Tmax, d_u_t)
        min_Z1_minus_L = d_z_l if min_Z1_minus_L is None else iv_min(min_Z1_minus_L, d_z_l)
        min_U_minus_Z1 = d_u_z if min_U_minus_Z1 is None else iv_min(min_U_minus_Z1, d_u_z)
        max_theta = theta_n if max_theta is None else iv_max(max_theta, theta_n)

    assert min_delta_bracket is not None
    assert min_Tmin_minus_L is not None
    assert min_U_minus_Tmax is not None
    assert min_Z1_minus_L is not None
    assert min_U_minus_Z1 is not None
    assert max_theta is not None

    raw = {
        "alpha_lo": a_lo,
        "alpha_hi": a_hi,
        "min_delta_bracket": min_delta_bracket,
        "min_Tmin_minus_L": min_Tmin_minus_L,
        "min_U_minus_Tmax": min_U_minus_Tmax,
        "min_Z1_minus_L": min_Z1_minus_L,
        "min_U_minus_Z1": min_U_minus_Z1,
        "max_theta": max_theta,
    }
    rec = {
        "name": name,
        "c_lo": c_lo_str,
        "c_hi": c_hi_str if c_hi_str is not None else "inf",
        "alpha_lo": iv_to_dict(a_lo),
        "alpha_hi": iv_to_dict(a_hi),
        "min_delta_bracket": iv_to_dict(min_delta_bracket),
        "min_Tmin_minus_L": iv_to_dict(min_Tmin_minus_L),
        "min_U_minus_Tmax": iv_to_dict(min_U_minus_Tmax),
        "min_Z1_minus_L": iv_to_dict(min_Z1_minus_L),
        "min_U_minus_Z1": iv_to_dict(min_U_minus_Z1),
        "max_theta": iv_to_dict(max_theta),
    }
    return rec, raw


def verify_rayleigh_witness(csts: dict[str, Ivm]) -> tuple[dict[str, Any], dict[str, Any]]:
    """Refine box J_1 (0 <= n < 100, keeping invariant tail) 16 times under T_infty^(0.100) and evaluate certified 8-mode Rayleigh lower bound."""
    a_lo = alpha_c(mp.iv.mpf("0.100"))
    L, U, C_U = build_box(
        ["1.10", "2.02", "1.92", "1.82"],
        ["4.16", "3.88", "3.48", "3.18"],
        "5.6",
        Q_CUTOFF,
    )
    N_REF = 100
    M_tab = [[M_entry(n, q) for q in range(Q_CUTOFF)] for n in range(N_REF)]
    sqx = [mp.iv.sqrt(2 * q + 1) for q in range(Q_CUTOFF)]

    for _ in range(16):
        gmin = [g_min(L[q], U[q], csts) for q in range(Q_CUTOFF)]
        gmax = [g_max(L[q], U[q], csts) for q in range(Q_CUTOFF)]
        new_L = list(L)
        new_U = list(U)
        for n in range(N_REF):
            x_n = mp.iv.mpf(2 * n + 1)
            pos_min = mp.iv.mpf(0)
            pos_max = mp.iv.mpf(0)
            for q in range(Q_CUTOFF):
                if q == n:
                    continue
                pos_min += M_tab[n][q] * sqx[q] * gmin[q]
                pos_max += M_tab[n][q] * sqx[q] * gmax[q]
            d_tail_m1 = mp.iv.mpf(Q_CUTOFF - n - 1)
            dm52 = (4 * mp.iv.sqrt(2) / 3) / (d_tail_m1 * mp.iv.sqrt(d_tail_m1))
            dm3 = mp.iv.mpf(1) / (d_tail_m1 * d_tail_m1)
            tail_up = x_n * (dm52 + csts["kappa_1"] * C_U * dm3)
            neg_max = (1 / (x_n * x_n)) * sqx[n] * gmax[n]
            neg_min = (1 / (x_n * x_n)) * sqx[n] * gmin[n]
            cand_L = 1 + a_lo * (pos_min - neg_max) / x_n
            cand_U = 1 + a_lo * (pos_max + tail_up - neg_min) / x_n
            new_L[n] = iv_max(L[n], cand_L)
            new_U[n] = iv_min(U[n], cand_U)
            assert new_L[n].b < new_U[n].a, f"Refinement box inverted/collapsed at n={n}"
        L, U = new_L, new_U

    M = 8
    z_bar = [(L[n] + U[n]) / 2 for n in range(M)]
    c_vec = [mp.iv.sqrt(mp.iv.sqrt(mp.iv.mpf(2 * n + 1) * z_bar[n])) / mp.iv.mpf(n + 1) for n in range(M)]

    num_low = mp.iv.mpf(0)
    den_high = mp.iv.mpf(0)
    num_mid = mp.iv.mpf(0)
    den_mid = mp.iv.mpf(0)
    for n in range(M):
        x_n = mp.iv.mpf(2 * n + 1)
        den_high += (c_vec[n] * c_vec[n]) / mp.iv.sqrt(x_n * L[n])
        den_mid += (c_vec[n] * c_vec[n]) / mp.iv.sqrt(x_n * z_bar[n])
        for m in range(M):
            x_m = mp.iv.mpf(2 * m + 1)
            P_nm = (mp.iv.mpf(0) if n == m else mp.iv.mpf(1) / mp.iv.mpf((n - m) ** 2)) + mp.iv.mpf(1) / mp.iv.mpf(
                (n + m + 1) ** 2
            )
            num_low += P_nm * c_vec[n] * c_vec[m] / mp.iv.sqrt(x_n * U[n] * x_m * U[m])
            num_mid += P_nm * c_vec[n] * c_vec[m] / mp.iv.sqrt(x_n * z_bar[n] * x_m * z_bar[m])

    mu_8_lower = a_lo * num_low / den_high
    mu_8_mid = a_lo * num_mid / den_mid
    rec = {
        "refinement_steps": 16,
        "refinement_n_limit": N_REF,
        "L_8_head": [iv_to_dict(L[n]) for n in range(M)],
        "U_8_head": [iv_to_dict(U[n]) for n in range(M)],
        "z_bar": [iv_to_dict(z) for z in z_bar],
        "c_vec": [iv_to_dict(v) for v in c_vec],
        "mu_8_certified_lower": iv_to_dict(mu_8_lower),
        "mu_8_midpoint": iv_to_dict(mu_8_mid),
    }
    raw = {
        "mu_8_certified_lower": mu_8_lower,
        "mu_8_midpoint": mu_8_mid,
    }
    return rec, raw


def verify_schur_upper() -> tuple[dict[str, Any], dict[str, Ivm]]:
    pi2_over_2 = (mp.iv.pi * mp.iv.pi) / 2
    schur_analytic_030 = alpha_c(mp.iv.mpf("0.30")) * pi2_over_2

    # Sharp row-sum check at c_hi = 0.18 with rigorous analytic tail q >= 2000 for 0 <= n < 100
    Q_SCHUR = 2000
    N_SCHUR = 100
    # For q >= Q_SCHUR and n < N_SCHUR: |n - q| = q - n >= 1901 and x_q >= 4001.
    # Also n + q + 1 > q - n, so (|n-q|^{-2} + (n+q+1)^{-2}) x_q^{-1/2} <= 2 (q-n)^{-2} / sqrt(4001).
    # Sum_{d >= 1901} d^{-2} <= 1 / 1900.
    tail_schur = mp.iv.mpf(2) / (mp.iv.mpf(Q_SCHUR - N_SCHUR) * mp.iv.sqrt(2 * Q_SCHUR + 1))
    max_row_sum: Ivm | None = None
    for n in range(N_SCHUR):
        rs = tail_schur
        for q in range(Q_SCHUR):
            inv_sqx = mp.iv.mpf(1) / mp.iv.sqrt(2 * q + 1)
            term = (mp.iv.mpf(0) if n == q else mp.iv.mpf(1) / mp.iv.mpf((n - q) ** 2)) + mp.iv.mpf(1) / mp.iv.mpf(
                (n + q + 1) ** 2
            )
            rs += term * inv_sqx
        max_row_sum = rs if max_row_sum is None else iv_max(max_row_sum, rs)
    assert max_row_sum is not None
    schur_exact_018 = alpha_c(mp.iv.mpf("0.18")) * max_row_sum

    rec = {
        "c_hi_analytic": "0.30",
        "analytic_bound_pi2_over_2": iv_to_dict(schur_analytic_030),
        "c_hi_sharp": "0.18",
        "max_row_sum_n0_to_99_with_tail": iv_to_dict(max_row_sum),
        "sharp_bound_018_n0_to_99": iv_to_dict(schur_exact_018),
    }
    raw = {
        "schur_analytic_030": schur_analytic_030,
        "schur_exact_018": schur_exact_018,
    }
    return rec, raw


def finite_j_coulomb_check_corroboration() -> list[dict[str, Any]]:
    """Corroborative only (outside the proof): finite-matrix + Gauss-Legendre energy quadrature check of full model (with R_l, S_l) at j=10, 20, 40."""
    H = 1.0
    m_mass = 0.5
    kF = 1.0
    eps_b = 4.0
    Ep = 0.5
    kTF = 1.0
    E_band = H * kF**2 / (2.0 * m_mass)
    D = math.sqrt(2.0 * m_mass / H) / kF
    N0 = m_mass * kF / (2.0 * math.pi**2)

    lam = 1.0
    E_star = 1.0
    nu_1 = 1.0
    Xi_1 = 0.5  # S = lam - nu_1 = 0

    n_u = 36
    xi, wi = np.polynomial.legendre.leggauss(n_u)
    s_01 = 0.5 * (xi + 1.0)
    w_01 = 0.5 * wi

    def L_lindhard(u: np.ndarray) -> np.ndarray:
        out = np.empty_like(u)
        small = u < 1e-4
        us = u[small]
        out[small] = 1.0 - us**2 / 3.0 - us**4 / 15.0
        ul = u[~small]
        one = np.isclose(ul, 1.0, atol=1e-12)
        res = np.empty_like(ul)
        res[one] = 0.5
        uo = ul[~one]
        res[~one] = 0.5 + (1.0 - uo**2) / (4.0 * uo) * np.log(np.abs((1.0 + uo) / (1.0 - uo)))
        out[~small] = res
        return out

    def S_and_R_l(k: np.ndarray, p: np.ndarray, l_arr: np.ndarray, t: float) -> tuple[np.ndarray, np.ndarray]:
        sc, wc = np.polynomial.legendre.leggauss(12)
        q2 = k[:, None, None] ** 2 + p[None, :, None] ** 2 - 2.0 * k[:, None, None] * p[None, :, None] * sc[None, None, :]
        q2 = np.maximum(q2, 1e-12)
        q = np.sqrt(q2)
        E2 = Ep**2 * (1.0 + q2 / (kTF**2 * L_lindhard(q / (2.0 * kF))))
        nu_l2 = (2.0 * math.pi * t * l_arr) ** 2
        A_kp = (2.0 * math.pi * N0 / eps_b) * np.sum(wc[None, None, :] / q2, axis=2)
        R_l = (2.0 * math.pi * N0 / eps_b) * np.einsum(
            "c,kpc,lkpc->lkp",
            wc,
            Ep**2 / q2,
            1.0 / (E2[None, :, :, :] + nu_l2[:, None, None, None]),
        )
        S_l = np.maximum(A_kp[None, :, :] - R_l, 0.0)
        return R_l, S_l

    # N_mat Matsubara frequencies and band dispersion y + E = (H / (2m)) p^2 (eq:dos-momentum, main-R2.tex:63)
    N_mat = 64
    a_disp = H / (2.0 * m_mass)

    results = []
    for j in [10, 20, 40]:
        Omega_j = E_star * (j**3)
        t_star = (lam * D) ** (2.0 / 3.0) * (Omega_j ** (4.0 / 3.0))

        def eval_at_c(c_val: float) -> tuple[float, float, float]:
            t = c_val * t_star
            x = 2.0 * np.arange(N_mat) + 1.0
            omega = math.pi * t * x

            y1 = -E_band * (1.0 - s_01)
            dy1 = E_band * w_01
            tu = s_01 * (1.0 - 1e-6)
            y2 = omega[0] * (tu / (1.0 - tu)) ** 2
            dy2 = omega[0] * 2.0 * tu / ((1.0 - tu) ** 3) * (1.0 - 1e-6) * w_01

            y_all = np.concatenate([y1, y2])
            dy_all = np.concatenate([dy1, dy2])
            rho_w = D * np.sqrt(np.maximum(y_all + E_band, 0.0)) * dy_all
            p_all = np.sqrt(np.maximum((y_all + E_band) / a_disp, 0.0))

            l_arr = np.arange(2 * N_mat + 1, dtype=float)
            nu_l2 = (2.0 * math.pi * t * l_arr) ** 2
            F_l = lam * (Omega_j**2 / (Omega_j**2 + nu_l2)) - nu_1 * (Xi_1**2 / (Xi_1**2 + nu_l2))
            R_l, S_l = S_and_R_l(p_all, p_all, l_arr, t)

            idx_n = np.arange(N_mat)[:, None]
            idx_q = np.arange(N_mat)[None, :]
            d_idx = np.abs(idx_n - idx_q)
            s_idx = idx_n + idx_q + 1
            F_diff = F_l[d_idx] - F_l[s_idx]
            F_sum = F_l[d_idx] + F_l[s_idx]

            Z = np.ones((N_mat, len(y_all)))
            for _ in range(120):
                wz = omega[:, None] * Z
                ker = rho_w[None, :] * wz / (wz**2 + y_all[None, :] ** 2)
                ker_int = np.sum(ker, axis=1)
                ph_term = (t / omega) * (F_diff @ ker_int)
                R_ker = np.matmul(R_l, ker.T).transpose(0, 2, 1)
                coul_term = (t / omega[:, None]) * np.sum(
                    R_ker[d_idx, idx_q, :] - R_ker[s_idx, idx_q, :], axis=1
                )
                Z_new = 1.0 + ph_term[:, None] + coul_term
                if np.max(np.abs(Z_new - Z)) < 1e-12:
                    Z = Z_new
                    break
                Z = Z_new

            wz = omega[:, None] * Z
            dmu = rho_w[None, :] / (wz**2 + y_all[None, :] ** 2)
            sq = np.sqrt(dmu)
            v = np.ones_like(sq)
            rayleigh_estimate = 0.0
            for _ in range(40):
                u = sq * v
                u_int = np.sum(u, axis=1)
                ph_out = t * sq * (F_sum @ u_int)[:, None]
                S_u = np.matmul(S_l, u.T).transpose(0, 2, 1)
                c_out = -t * sq * np.sum(
                    S_u[d_idx, idx_q, :] + S_u[s_idx, idx_q, :],
                    axis=1,
                )
                Lv = ph_out + c_out
                rayleigh_estimate = float(np.sum(v * Lv))
                nrm = np.linalg.norm(Lv)
                if nrm == 0:
                    break
                v = Lv / nrm

            return float(Z[0, 0]), float(np.max(Z)), rayleigh_estimate

        z0_lo, zmax_lo, rayleigh_lo = eval_at_c(0.100)
        z0_hi, _, rayleigh_hi = eval_at_c(0.30)
        lo, hi = 0.100, 0.30
        for _ in range(18):
            mid = 0.5 * (lo + hi)
            _, _, rayleigh_mid = eval_at_c(mid)
            if rayleigh_mid > 1.0:
                lo = mid
            else:
                hi = mid
        results.append(
            {
                "j": j,
                "Omega_j": Omega_j,
                "t_star": t_star,
                "power_rayleigh_c_lo_estimate": rayleigh_lo,
                "power_rayleigh_c_hi_estimate": rayleigh_hi,
                "heuristic_bisection_midpoint": 0.5 * (lo + hi),
                "Z0_at_c_lo": z0_lo,
                "Zmax_at_c_lo": zmax_lo,
                "Z0_at_c_hi": z0_hi,
            }
        )
    return results


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    csts = compute_constants()
    step1_tail = verify_step1_tail(csts)

    box_specs = [
        ("J1", "0.100", "0.116", ["1.10", "2.02", "1.92", "1.82"], ["4.16", "3.88", "3.48", "3.18"], "5.6"),
        ("J2", "0.114", "0.186", ["1.01", "1.48", "1.44", "1.38"], ["3.40", "3.25", "2.98", "2.78"], "4.7"),
        ("J3", "0.184", None, ["1.00", "1.00", "1.00", "1.00"], ["2.15", "2.20", "2.10", "2.00"], "2.6"),
    ]
    box_recs = []
    box_raws = []
    for spec in box_specs:
        rec, raw = verify_box(*spec, csts=csts)
        box_recs.append(rec)
        box_raws.append(raw)

    rayleigh_rec, rayleigh_raw = verify_rayleigh_witness(csts)
    schur_rec, schur_raw = verify_schur_upper()

    # Proof-path interval assertions (using outward-rounded .a / .b endpoints)
    proof_checks = {
        "step1_M_np1_gt_09997": mp.iv.mpf(step1_tail["M_n_np1_min"]["lo"]).a > mp.mpf("0.9997"),
        "step1_pos_coeff_gt_0930": mp.iv.mpf(step1_tail["step1_pos_coeff"]["lo"]).a > mp.mpf("0.930"),
        "step1_neg_bound_lt_0004": mp.iv.mpf(step1_tail["step1_neg_bound"]["hi"]).b < mp.mpf("0.004"),
        "step1_pos_margin_gt_0": mp.iv.mpf(step1_tail["step1_pos_margin_n30"]["lo"]).a > 0,
        "step1_q_le3_lt_11": mp.iv.mpf(step1_tail["q_le3_sqrt_xq_gmax_bound"]["hi"]).b < 11,
        "step1_upper_J1_margin_gt_073": mp.iv.mpf(step1_tail["step1_upper_margin_J1"]["lo"]).a > mp.mpf("0.73"),
        "step1_upper_J3_margin_gt_096": mp.iv.mpf(step1_tail["step1_upper_margin_J3"]["lo"]).a > mp.iv.mpf("0.96").b,
        "I_env_lt_5_over_3": csts["I_env"].b < csts["I_env_majorant"].a,
        "step1_theta_n30_lt_067": mp.iv.mpf(step1_tail["step1_theta_n30_bound"]["hi"]).b < mp.iv.mpf("0.67").a,
        "step2_tail_J1_lt_00004": mp.iv.mpf(step1_tail["step2_tail_J1_bound"]["hi"]).b < mp.mpf("0.0004"),
        "boxes_min_delta_bracket_gt_0": all(r["min_delta_bracket"].a > 0 for r in box_raws),
        "boxes_min_Tmin_minus_L_ge_0": all(r["min_Tmin_minus_L"].a >= 0 for r in box_raws),
        "boxes_J1_J2_Tmin_minus_L_gt_00137": all(r["min_Tmin_minus_L"].a > mp.mpf("0.0137") for r in box_raws[:2]),
        "boxes_min_U_minus_Tmax_gt_0": all(r["min_U_minus_Tmax"].a > 0 for r in box_raws),
        "boxes_min_Z1_minus_L_ge_0": all(r["min_Z1_minus_L"].a >= 0 for r in box_raws),
        "boxes_J1_J2_Z1_minus_L_gt_0034": all(r["min_Z1_minus_L"].a > mp.mpf("0.034") for r in box_raws[:2]),
        "boxes_min_U_minus_Z1_gt_0": all(r["min_U_minus_Z1"].a > 0 for r in box_raws),
        "boxes_theta_lt_0975_086_045": all(
            r["max_theta"].b < mp.iv.mpf(limit).a
            for r, limit in zip(box_raws, ("0.975", "0.86", "0.45"), strict=True)
        ),
        "rayleigh_mu_8_lower_gt_101": rayleigh_raw["mu_8_certified_lower"].a > mp.mpf("1.01"),
        "rayleigh_mu_8_lower_gt_1033": rayleigh_raw["mu_8_certified_lower"].a > mp.mpf("1.033"),
        "schur_analytic_030_lt_1": schur_raw["schur_analytic_030"].b < 1,
        "schur_exact_018_n0_to_99_lt_1": schur_raw["schur_exact_018"].b < 1,
    }
    proof_assertions_passed = all(proof_checks.values())
    for k, ok in proof_checks.items():
        assert ok, f"Proof interval assertion failed: {k}"

    # Corroborative only (outside the proof): finite-j full-model Coulomb checks
    finite_j = finite_j_coulomb_check_corroboration()
    corroborative_checks_passed = all(
        r["power_rayleigh_c_lo_estimate"] > 1.0 and r["power_rayleigh_c_hi_estimate"] < 1.0
        for r in finite_j
    )
    assert corroborative_checks_passed, "Corroborative finite-j check failed"

    receipt = {
        "arithmetic": "mpmath.iv outward-rounded interval arithmetic (proof path)",
        "precision_digits": 50,
        "enclosure_string_digits": STR_DIGITS,
        "q_cutoff": Q_CUTOFF,
        "n_core": N_CORE,
        "constants": {k: iv_to_dict(v) for k, v in csts.items()},
        "step1_analytic_tail": step1_tail,
        "boxes": box_recs,
        "rayleigh_witness": rayleigh_rec,
        "schur_upper": schur_rec,
        "proof_checks": proof_checks,
        "proof_assertions_passed": proof_assertions_passed,
        "corroborative_outside_proof": {
            "status": "heuristic float64 diagnostics, outside the proof",
            "limitations": "Width iteration may exhaust its cap; width and eigenpair convergence are not checked by these assertions. Endpoint Rayleigh signs and the estimated bisection midpoint do not certify a crossing, even on the finite grid.",
            "a_disp": "H / (2 * m_mass) (eq:dos-momentum, main-R2.tex:63)",
            "finite_j_coulomb_checks": finite_j,
            "corroborative_checks_passed": corroborative_checks_passed,
        },
        "all_assertions_passed": proof_assertions_passed and corroborative_checks_passed,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8", newline="\n")
    print("proof_assertions_passed:", proof_assertions_passed)
    print("corroborative_checks_passed:", corroborative_checks_passed)
    print("all_assertions_passed:", receipt["all_assertions_passed"])
    for b in box_recs:
        print(
            b["name"],
            "min_delta_bracket:", b["min_delta_bracket"],
            "min_Tmin_minus_L:", b["min_Tmin_minus_L"],
            "min_U_minus_Tmax:", b["min_U_minus_Tmax"],
            "max_theta:", b["max_theta"],
        )
    print("rayleigh mu_8_certified_lower:", rayleigh_rec["mu_8_certified_lower"])
    print("rayleigh mu_8_midpoint:", rayleigh_rec["mu_8_midpoint"])
    print("schur_030:", schur_rec["analytic_bound_pi2_over_2"])
    print("schur_018:", schur_rec["sharp_bound_018_n0_to_99"])
    for r in finite_j:
        print("corroborative finite_j:", r)


if __name__ == "__main__":
    main()
