"""Deterministic verification script for DynEscGap-SNeg (full Coulomb R_l, S_l)."""

import argparse
import json
import math
import time
import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.sparse.linalg import LinearOperator, eigsh


def compute_theorem1_constants(H, m, kF, eps_b, Ep, kTF, lam, E_star, nu_list, Xi_list):
    """Evaluate PROOF.md equations (6)–(9) by 50-digit point arithmetic."""
    mp.mp.dps = 50
    H = mp.mpf(H)
    m = mp.mpf(m)
    kF = mp.mpf(kF)
    eps_b = mp.mpf(eps_b)
    Ep = mp.mpf(Ep)
    kTF = mp.mpf(kTF)
    lam = mp.mpf(lam)
    E_star = mp.mpf(E_star)

    E = H * kF**2 / (2 * m)
    a = H / (4 * m)
    D = mp.sqrt(2 * m / H) / kF
    N0 = m * kF / (2 * mp.pi**2)

    lam_minus = sum(mp.mpf(nu) for nu in nu_list)
    S = lam - lam_minus
    assert S < 0, f"Expected S < 0, got {S}"
    abs_S = -S

    neg_moment2 = sum(mp.mpf(nu) * mp.mpf(Xi)**2 for nu, Xi in zip(nu_list, Xi_list))
    t_neg = mp.sqrt(neg_moment2 / (2 * mp.pi**2 * abs_S))

    zeta_3_2 = mp.zeta(mp.mpf("1.5"))
    c1 = mp.sqrt(2 * mp.sqrt(3) * zeta_3_2 * lam / (mp.pi**2 * abs_S))
    K0 = lam * D * mp.sqrt(E) / (3 * mp.pi * c1**2)
    K1 = (3 * lam * D / mp.sqrt(mp.pi)) * (
        mp.mpf(1) / (12 * c1**2) + mp.sqrt(2) * zeta_3_2 / (2 * mp.pi**2 * c1**2)
    )
    CV = (26 * mp.power(8, mp.mpf("0.25")) * H) / (9 * mp.power(mp.pi, mp.mpf("2.5")) * eps_b * mp.sqrt(a))
    coul_rhs = (8 * mp.sqrt(2) * CV * mp.sqrt(K1)) / (mp.sqrt(mp.pi) * D * abs_S)
    T_coul = mp.power(coul_rhs, mp.mpf(4) / mp.mpf(3)) + 1

    T0 = max(
        t_neg,
        4 * a * kF**2 / mp.pi,
        Ep,
        mp.mpf(1),
        CV**2,
        ((2 + K0) ** 2) / (K1**2),
        T_coul,
    )
    return {
        "E": E,
        "a": a,
        "D": D,
        "N0": N0,
        "S": S,
        "abs_S": abs_S,
        "t_neg": t_neg,
        "c1": c1,
        "K0": K0,
        "K1": K1,
        "CV": CV,
        "coul_rhs": coul_rhs,
        "T_coul": T_coul,
        "T0": T0,
        "E_star": E_star,
    }


def verify_theorem1_inequalities(consts, j_values):
    """Spot-check consequences of the analytic threshold by point arithmetic."""
    mp.mp.dps = 50
    T0 = consts["T0"]
    c1 = consts["c1"]
    E_star = consts["E_star"]
    coul_rhs = consts["coul_rhs"]

    # Sample 4 + log(M) <= 4 * sqrt(M); the proof is analytic.
    max_log_diff = mp.mpf("-inf")
    for k in range(0, 500):
        M = mp.mpf(1) + mp.mpf(k) * mp.mpf("0.1")
        diff = (4 + mp.log(M)) - 4 * mp.sqrt(M)
        if diff > max_log_diff:
            max_log_diff = diff
    assert max_log_diff <= 0

    j_checks = []
    for j in j_values:
        Om = E_star * (j**3)
        t_break = max(T0, c1 * Om)
        lhs_34 = mp.power(t_break, mp.mpf("0.75"))
        ratio = float(lhs_34 / coul_rhs)
        assert lhs_34 > coul_rhs, f"Contradiction inequality failed at j={j}"
        j_checks.append(
            {
                "j": int(j),
                "Omega_j": float(Om),
                "t_break": float(t_break),
                "t_break_over_j3": float(t_break / (j**3)),
                "lhs_t34_over_rhs": ratio,
            }
        )
    return {"max_4_plus_logM_minus_4sqrtM": float(max_log_diff), "j_checks": j_checks}


def bare_A_matrix(p_nodes, N0, eps_b):
    """Full-band spherically averaged bare Coulomb kernel A(p_i, p_j)."""
    P1 = p_nodes[:, None]
    P2 = p_nodes[None, :]
    diff = np.abs(P1 - P2)
    mask_diag = diff < 1e-12
    safe_diff = np.where(mask_diag, 1.0, diff)
    ratio = (P1 + P2) / safe_diff
    A = (2.0 * np.pi * N0 / (eps_b * P1 * P2)) * np.log(ratio)
    # Regularize diagonal using quadrature cell width estimate
    # For off-diagonal exact formula; diagonal replaced by cell-averaged log kernel:
    # Since p_i != p_j for distinct Gauss-Legendre nodes, only i == j hits mask_diag.
    if len(p_nodes) > 1:
        dp = np.empty_like(p_nodes)
        dp[1:-1] = 0.5 * (p_nodes[2:] - p_nodes[:-2])
        dp[0] = p_nodes[1] - p_nodes[0]
        dp[-1] = p_nodes[-1] - p_nodes[-2]
        h = 0.5 * dp
        diag_val = (2.0 * np.pi * N0 / (eps_b * p_nodes**2)) * (
            np.log(2.0 * p_nodes / np.maximum(h, 1e-15)) + 1.0
        )
        np.fill_diagonal(A, diag_val)
    return A


def lindhard_L(u):
    u = np.asarray(u, dtype=np.float64)
    out = np.empty_like(u)
    small = u < 1e-4
    us = u[small]
    out[small] = 1.0 - us**2 / 3.0 - us**4 / 15.0
    ul = u[~small]
    near1 = np.abs(ul - 1.0) < 1e-8
    res = np.empty_like(ul)
    res[near1] = 0.5
    u_ok = ul[~near1]
    res[~near1] = 0.5 + ((1.0 - u_ok**2) / (4.0 * u_ok)) * np.log(
        np.abs((1.0 + u_ok) / (1.0 - u_ok))
    )
    out[~small] = res
    return out


def screened_Rl_matrices(p_nodes, N0, eps_b, Ep, kTF, kF, t, max_l, nq=16):
    """Compute R_l(p_i, p_j; t) for l = 0..max_l using Gauss-Legendre in q."""
    P1 = p_nodes[:, None]
    P2 = p_nodes[None, :]
    q_lo = np.abs(P1 - P2)
    q_hi = P1 + P2
    gq, gwq = leggauss(nq)
    half = 0.5 * (q_hi - q_lo)
    mid = 0.5 * (q_hi + q_lo)
    # q_pts shape: (Np, Np, nq)
    q_pts = mid[:, :, None] + half[:, :, None] * gq[None, None, :]
    q_safe = np.maximum(q_pts, 1e-14)
    L_val = lindhard_L(q_safe / (2.0 * kF))
    E_q2 = (Ep**2) * (1.0 + (q_safe**2 / (kTF**2)) / np.maximum(L_val, 1e-15))
    pref = (2.0 * np.pi * N0 / eps_b) * (half / np.maximum(P1 * P2, 1e-30))

    R_list = []
    for l in range(max_l + 1):
        nu_l2 = (2.0 * np.pi * t * l) ** 2
        integrand = (1.0 / q_safe) * ((Ep**2) / (E_q2 + nu_l2))
        R_l = pref * np.sum(integrand * gwq[None, None, :], axis=2)
        R_list.append(R_l)
    return R_list


def make_energy_grid():
    """Multi-panel log-spaced Gauss-Legendre continuum grid in p = sqrt(2m(y+E)/H) -> y(p)."""
    panels = [
        (0.0, 2.0, 10, False),
        (2.0, 50.0, 12, True),
        (50.0, 1500.0, 12, True),
        (1500.0, 100000.0, 10, True),
    ]
    ps, dps = [], []
    for a, b, n, use_log in panels:
        g, w = leggauss(n)
        if not use_log:
            p = 0.5 * (b - a) * (g + 1.0) + a
            dp = 0.5 * (b - a) * w
        else:
            la, lb = math.log(a), math.log(b)
            p = np.exp(0.5 * (lb - la) * (g + 1.0) + la)
            dp = p * 0.5 * (lb - la) * w
        ps.append(p)
        dps.append(dp)
    return np.concatenate(ps), np.concatenate(dps)


def solve_full_coulomb_case(H, m, kF, eps_b, Ep, kTF, lam, Om, nu, Xi, t, Nm=160, alpha=1.0):
    """Iterate the finite-grid N1 map and report positive returned Ritz samples."""
    E = H * kF**2 / (2.0 * m)
    D = math.sqrt(2.0 * m / H) / kF
    p, dp = make_energy_grid()
    y = H * p**2 / (2.0 * m) - E
    rho = D * np.sqrt(np.maximum(y + E, 0.0))
    dy = (H * p / m) * dp
    w_y = rho * dy

    N0 = m * kF / (2.0 * math.pi**2)
    A = bare_A_matrix(p, N0, eps_b)
    R_list = screened_Rl_matrices(p, N0, eps_b, Ep, kTF, kF, t, max_l=2 * Nm - 1, nq=16)

    n_idx = np.arange(Nm, dtype=np.int64)
    x_n = 2.0 * n_idx + 1.0
    om_n = math.pi * t * x_n

    l_idx = np.arange(2 * Nm + 1, dtype=np.float64)
    F_l = lam * (Om**2) / (Om**2 + (2.0 * math.pi * t * l_idx) ** 2) - nu * (Xi**2) / (
        Xi**2 + (2.0 * math.pi * t * l_idx) ** 2
    )

    idx_diff = np.abs(n_idx[:, None] - n_idx[None, :])
    idx_sum = n_idx[:, None] + n_idx[None, :] + 1
    F_mat = F_l[idx_diff] - F_l[idx_sum]

    R_stack = np.stack(R_list, axis=0)
    Np = len(p)

    Z = np.ones((Nm, Np), dtype=np.float64)
    status = "max_iter"
    iters_done = 0
    for it in range(1, 401):
        iters_done = it
        wZ = om_n[:, None] * Z
        fz = wZ / (wZ**2 + y[None, :] ** 2)
        int_fz = np.sum(fz * w_y[None, :], axis=1)
        ph_part = F_mat @ int_fz

        wf = fz * w_y[None, :]
        RW = np.matmul(R_stack, wf.T)  # (2*Nm, Np, Nm)
        coul_part = np.empty((Nm, Np), dtype=np.float64)
        for n in range(Nm):
            coul_part[n] = np.sum(RW[idx_diff[n], :, n_idx] - RW[idx_sum[n], :, n_idx], axis=0)

        Z_map = 1.0 + (t / om_n[:, None]) * (ph_part[:, None] + coul_part)
        Z_next = (1.0 - alpha) * Z + alpha * Z_map
        if np.min(Z_next) < 1.0 - 1e-12:
            status = f"neg@{it}"
            Z = Z_next
            break
        resid = float(np.max(np.abs(Z_map - Z)))
        Z = Z_next
        if resid < 1e-10:
            status = f"ok@{it}"
            break

    if not status.startswith("ok"):
        return {
            "t": float(t),
            "status": status,
            "iters": iters_done,
            "min_Z": float(np.min(Z)),
            "max_Z": float(np.max(Z)),
            "positive_ritz_values": None,
        }

    # Build symmetric L_t on H_t = l2(Nm x Np, weight w_y * d_n)
    d_ny = 1.0 / ((om_n[:, None] * Z) ** 2 + y[None, :] ** 2)
    mu_ny = w_y[None, :] * d_ny
    sqrt_mu = np.sqrt(mu_ny)
    Ndim = Nm * Np
    F_pair = F_l[idx_diff] + F_l[idx_sum]
    S_stack = A[None, :, :] - R_stack

    def matvec(v):
        U = v.reshape(Nm, Np) * sqrt_mu
        ph_u = F_pair @ np.sum(U, axis=1)
        SW = np.matmul(S_stack, U.T)
        coul_u = np.empty((Nm, Np), dtype=np.float64)
        for n in range(Nm):
            coul_u[n] = np.sum(SW[idx_diff[n], :, n_idx] + SW[idx_sum[n], :, n_idx], axis=0)
        return (t * sqrt_mu * (ph_u[:, None] - coul_u)).ravel()

    op = LinearOperator((Ndim, Ndim), matvec=matvec, dtype=np.float64)
    v0 = np.sin(np.arange(1, Ndim + 1, dtype=np.float64))
    w_lm = eigsh(op, k=10, which="LM", v0=v0, tol=1e-9, return_eigenvectors=False)
    pos = sorted([float(x) for x in w_lm if x > 0.0], reverse=True)
    return {
        "t": float(t),
        "status": status,
        "iters": iters_done,
        "min_Z": float(np.min(Z)),
        "max_Z": float(np.max(Z)),
        "positive_ritz_values": pos[:3],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="replay-receipt.json")
    args = parser.parse_args()

    t0 = time.time()
    H, m, kF, eps_b, Ep, kTF = 1.0, 0.5, 1.0, 1.0, 1.0, 1.0
    E_star = 1.0

    consts_s01 = compute_theorem1_constants(H, m, kF, eps_b, Ep, kTF, 0.1, E_star, [0.2], [1.0])
    consts_s1 = compute_theorem1_constants(H, m, kF, eps_b, Ep, kTF, 1.0, E_star, [2.0], [1.0])
    consts_s5 = compute_theorem1_constants(H, m, kF, eps_b, Ep, kTF, 1.0, E_star, [6.0], [1.0])

    thm1_s01 = verify_theorem1_inequalities(consts_s01, [1, 5, 10, 20])
    thm1_s1 = verify_theorem1_inequalities(consts_s1, [1, 5, 10, 20])
    thm1_s5 = verify_theorem1_inequalities(consts_s5, [1, 5, 10, 20])

    j = 20
    Om = E_star * (j**3)

    # Weak-coupling samples of the finite-grid undamped N1 iteration.
    t_s01 = [1.0, 5.0, 10.0, 20.0, 32.0, 64.0, 100.0, 200.0, 400.0, 600.0, 800.0]
    scan_s01 = [
        solve_full_coulomb_case(H, m, kF, eps_b, Ep, kTF, 0.1, Om, 0.2, 1.0, t, Nm=160, alpha=1.0)
        for t in t_s01
    ]
    assert scan_s01[0]["status"].startswith("neg")
    for idx in range(1, 9):
        assert scan_s01[idx]["status"].startswith("ok")
        assert scan_s01[idx]["positive_ritz_values"][0] > 1.0 > scan_s01[idx]["positive_ritz_values"][1]
    assert scan_s01[9]["status"].startswith("neg")
    assert scan_s01[10]["status"].startswith("neg")

    # Strong-coupling samples on opposite sides of 1; no crossing is certified.
    t_s1 = [1.0, 10.0, 32.0, 48.0, 64.0, 80.0, 120.0, 160.0, 400.0, 600.0, 800.0]
    scan_s1 = [
        solve_full_coulomb_case(H, m, kF, eps_b, Ep, kTF, 1.0, Om, 2.0, 1.0, t, Nm=160, alpha=1.0)
        for t in t_s1
    ]
    assert scan_s1[0]["status"].startswith("neg")
    assert scan_s1[5]["status"].startswith("ok") and scan_s1[5]["positive_ritz_values"][1] < 1.0  # t=80
    assert scan_s1[6]["status"].startswith("ok") and scan_s1[6]["positive_ritz_values"][1] > 1.0  # t=120
    assert scan_s1[9]["status"].startswith("neg")
    assert scan_s1[10]["status"].startswith("neg")

    # Finite-grid iteration checks at the analytic t_break(20).
    t_brk_s01 = thm1_s01["j_checks"][-1]["t_break"]
    t_brk_s1 = thm1_s1["j_checks"][-1]["t_break"]
    t_brk_s5 = thm1_s5["j_checks"][-1]["t_break"]
    brk_s01 = solve_full_coulomb_case(H, m, kF, eps_b, Ep, kTF, 0.1, Om, 0.2, 1.0, t_brk_s01, Nm=140, alpha=1.0)
    brk_s1 = solve_full_coulomb_case(H, m, kF, eps_b, Ep, kTF, 1.0, Om, 2.0, 1.0, t_brk_s1, Nm=140, alpha=1.0)
    brk_s5 = solve_full_coulomb_case(H, m, kF, eps_b, Ep, kTF, 1.0, Om, 6.0, 1.0, t_brk_s5, Nm=140, alpha=1.0)
    assert not brk_s01["status"].startswith("ok")
    assert not brk_s1["status"].startswith("ok")
    assert not brk_s5["status"].startswith("ok")

    receipt = {
        "packet": "DynEscGap-SNeg",
        "scope": "Point-arithmetic threshold checks and float64 finite-grid diagnostics only; no certificate of a continuum crossing or its absence.",
        "positive_ritz_values": "At most the three largest positive values among the ten largest-magnitude Ritz values requested from ARPACK; not certified eigenvalue ranks.",
        "tolerance": {
            "mpmath_dps": 50,
            "fixed_point_tol": 1e-10,
            "quadrature": "Multi-panel Gauss-Legendre Np=44 up to p=1e5, nq=16",
        },
        "params": {"H": H, "m": m, "kF": kF, "eps_b": eps_b, "Ep": Ep, "kTF": kTF, "E_star": E_star},
        "theorem1_analytic_s_minus0_1": {
            "c1": float(consts_s01["c1"]),
            "T0": float(consts_s01["T0"]),
            "T_coul": float(consts_s01["T_coul"]),
            "t_neg": float(consts_s01["t_neg"]),
            "K0": float(consts_s01["K0"]),
            "K1": float(consts_s01["K1"]),
            "C_V": float(consts_s01["CV"]),
            "checks": thm1_s01,
        },
        "theorem1_analytic_s_minus1": {
            "c1": float(consts_s1["c1"]),
            "T0": float(consts_s1["T0"]),
            "T_coul": float(consts_s1["T_coul"]),
            "t_neg": float(consts_s1["t_neg"]),
            "K0": float(consts_s1["K0"]),
            "K1": float(consts_s1["K1"]),
            "C_V": float(consts_s1["CV"]),
            "checks": thm1_s1,
        },
        "theorem1_analytic_s_minus5": {
            "c1": float(consts_s5["c1"]),
            "T0": float(consts_s5["T0"]),
            "T_coul": float(consts_s5["T_coul"]),
            "t_neg": float(consts_s5["t_neg"]),
            "K0": float(consts_s5["K0"]),
            "K1": float(consts_s5["K1"]),
            "C_V": float(consts_s5["CV"]),
            "checks": thm1_s5,
        },
        "j20_undamped_N1_s_minus0_1": scan_s01,
        "j20_undamped_N1_s_minus1": scan_s1,
        "t_break_numerical_checks": {"s_minus0_1": brk_s01, "s_minus1": brk_s1, "s_minus5": brk_s5},
        "wall_seconds": round(time.time() - t0, 3),
        "all_checks_passed": True,
    }
    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(receipt, fh, indent=2)
        fh.write("\n")


if __name__ == "__main__":
    main()
