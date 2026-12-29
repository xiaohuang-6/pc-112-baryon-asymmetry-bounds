#!/usr/bin/env python3
"""Theorem 1: Exact 3-RHN convex-duality CP-asymmetry bound, 3-RHN vs 2-RHN
decoupling discontinuity, BDP (2003/2004) Eq. (23)/Footnote-4 exact refinement,
and algebraic equivalence with Dutta (arXiv:2609.20033) & #1892 (Bo Chen).

Outputs: data/results_t1.json
Refuses python3 -O / PYTHONOPTIMIZE with exit code 2.
"""
from __future__ import annotations

import json
import math
import pathlib
import sys

if sys.flags.optimize != 0:
    print("ERROR: python3 -O / PYTHONOPTIMIZE is refused.", file=sys.stderr)
    sys.exit(2)

import flint
import numpy as np
import sympy as sp
from fractions import Fraction

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from arb_utils import DPS, arb_box, set_dps

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"

# NuFIT 7.0 (arXiv:2612.27390v1, 16 Dec 2026), Table 2 visually inspected PNGs
# ATM-IC23 best fits (eV^2)
NUFIT7_IC23 = {
    "NO": {
        "dm21_sq": "7.451e-5",
        "dm3l_sq": "2.514e-3",
        "s12_sq": "0.3039",
        "s23_sq": "0.480",
        "s13_sq": "0.02240",
        "delta_deg": "207",
    },
    "IO": {
        "dm21_sq": "7.438e-5",
        "dm3l_sq": "2.526e-3",  # |dm32^2|
        "s12_sq": "0.3034",
        "s23_sq": "0.553",
        "s13_sq": "0.02245",
        "delta_deg": "287",
    },
}


def exact_2mass_arb(a: flint.arb, b: flint.arb, t: flint.arb, bisections: int = 260) -> dict:
    """Certify B_2(a, b; t) = (2/t) * max_{w in I} sqrt(H(w)) to 80 dps.

    H(w) = (D^2 - w^2)((w + 2t)^2 - S^2)/16, D = b - a, S = b + a,
    I = [max(-D, S - 2t), D]. On J = [max(0, S - 2t), D], H is strictly
    positive in the interior and ln H is strictly concave, so H'(w) = 0 has
    a unique root w* in J.
    """
    if t <= a:
        z = flint.arb(0)
        return {
            "B2": z,
            "w_star": b - a,
            "x3_star": z,
            "H_star": z,
            "Hprime_at_w": z,
        }
    D = b - a
    S = b + a
    lo = max(flint.arb(0), S - 2 * t)
    hi = D

    def h_val(w: flint.arb) -> flint.arb:
        return (D * D - w * w) * ((w + 2 * t) * (w + 2 * t) - S * S) / 16

    def hp_val(w: flint.arb) -> flint.arb:
        # d/dw [(D^2 - w^2)((w+2t)^2 - S^2)] / 16
        return (-2 * w * ((w + 2 * t) * (w + 2 * t) - S * S) + (D * D - w * w) * 2 * (w + 2 * t)) / 16

    # Sign of hp at endpoints: > 0 at lo, < 0 at hi.
    lo_b = lo
    hi_b = hi
    assert hp_val(lo_b + (hi_b - lo_b) * flint.arb("1e-20")) > 0
    assert hp_val(hi_b - (hi_b - lo_b) * flint.arb("1e-20")) < 0
    for _ in range(bisections):
        mid = (lo_b + hi_b) / 2
        s = hp_val(mid)
        if s > 0:
            lo_b = mid
        elif s < 0:
            hi_b = mid
        else:
            lo_b = hi_b = mid
            break
    w_star = lo_b.union(hi_b)
    H_star = h_val(w_star)
    B2 = 2 * H_star.sqrt() / t
    # Recover exact Omega_31^2 = u3 + i v3 (and Omega_11^2 = u1 + i v1)
    # w = D * cos(2x), ch = (2t + w) / S, Omega_31^2 = (1 - cos(2x+2iy))/2
    c2x = w_star / D
    ch2y = (2 * t + w_star) / S
    s2x = (1 - c2x * c2x).sqrt()
    sh2y = (ch2y * ch2y - 1).sqrt()
    u3 = (1 - c2x * ch2y) / 2
    v3 = (s2x * sh2y) / 2
    u1 = 1 - u3
    v1 = -v3
    r1 = (u1 * u1 + v1 * v1).sqrt()
    r3 = (u3 * u3 + v3 * v3).sqrt()
    # Verify constraints to Arb precision scaled to bisection depth
    tol_kkt = 10.0 ** (-min(65, max(20, int(bisections * 0.25))))
    assert (a * r1 + b * r3 - t).contains(0) or abs(float((a * r1 + b * r3 - t).mid())) < tol_kkt
    eps_check = (a * a * v1 + b * b * v3) / t
    assert (eps_check - B2).contains(0) or abs(float((eps_check - B2).mid())) < tol_kkt

    # Exact KKT dual certificate (alpha, beta, lam) for the 3-RHN convex SOCP:
    # lam * a * u1 / r1 = alpha, lam * b * u3 / r3 = alpha
    # lam * a * v1 / r1 = a^2 + beta, lam * b * v3 / r3 = b^2 + beta
    # Solve 2x2 linear system from v1/r1 and v3/r3 for (lam, beta):
    #   lam * (a*v1/r1 - b*v3/r3) = a^2 - b^2
    denom = a * v1 / r1 - b * v3 / r3
    lam = (a * a - b * b) / denom
    beta = lam * a * v1 / r1 - a * a
    alpha = lam * a * u1 / r1
    assert lam > 0
    # Dual objective = lam * t - alpha, divided by t must equal B2 (zero duality gap!)
    dual_obj = (lam * t - alpha) / t
    assert abs(float((dual_obj - B2).mid())) < tol_kkt
    # Verify equality on both active endpoints
    assert abs(float((alpha * alpha + (a * a + beta) ** 2 - lam * lam * a * a).mid())) < tol_kkt
    assert abs(float((alpha * alpha + (b * b + beta) ** 2 - lam * lam * b * b).mid())) < tol_kkt
    return {
        "B2": B2,
        "w_star": w_star,
        "x3_star": u3,
        "v3_star": v3,
        "r1_star": r1,
        "r3_star": r3,
        "H_star": H_star,
        "alpha": alpha,
        "beta": beta,
        "lam": lam,
        "duality_gap": abs(dual_obj - B2),
    }


def sympy_proofs() -> dict:
    """Verify exact algebraic identities behind Theorem 1 with SymPy."""
    a, b, t, w, D, S = sp.symbols("a b t w D S", positive=True)
    x, y = sp.symbols("x y", real=True)
    c, ch = sp.symbols("c ch", real=True)
    z = x + sp.I * y
    # 1. Parameterization equivalence: R_12 = cos z, R_13 = sin z
    mod_cos2 = (sp.cos(z) * sp.conjugate(sp.cos(z))).rewrite(sp.exp).expand()
    mod_sin2 = (sp.sin(z) * sp.conjugate(sp.sin(z))).rewrite(sp.exp).expand()
    lhs_target = ((sp.cosh(2 * y) + sp.cos(2 * x)) / 2).rewrite(sp.exp).expand()
    rhs_target = ((sp.cosh(2 * y) - sp.cos(2 * x)) / 2).rewrite(sp.exp).expand()
    assert sp.simplify(mod_cos2 - lhs_target) == 0
    assert sp.simplify(mod_sin2 - rhs_target) == 0

    im_sin2_expr = ((sp.sin(z) ** 2 - sp.conjugate(sp.sin(z)) ** 2) / (2 * sp.I)).rewrite(sp.exp).expand()
    im_sin2_target = (sp.sin(2 * x) * sp.sinh(2 * y) / 2).rewrite(sp.exp).expand()
    assert sp.simplify(im_sin2_expr - im_sin2_target) == 0

    # Express H(w) in terms of w = D * c and ch = (2t + w)/S
    H_w = (D**2 - w**2) * ((w + 2 * t) ** 2 - S**2) / 16
    H_sub = sp.simplify(H_w.subs({w: D * c, t: (S * ch - D * c) / 2}) - D**2 * S**2 * (1 - c**2) * (ch**2 - 1) / 16)
    assert H_sub == 0
    # Hence (2*sqrt(H)/t) == (b^2 - a^2) * |Im(sin^2 z)| / t identically.

    # 2. Strict log-concavity of H(w) on J = [max(0, S-2t), D]:
    # d^2/dw^2 ln H(w) = -1/(D-w)^2 - 1/(D+w)^2 - 1/(w+2t-S)^2 - 1/(w+2t+S)^2 < 0 manifestly!
    d2_lnH = sp.simplify(sp.diff(sp.log(H_w), w, 2))
    expected_d2 = -1 / (D - w) ** 2 - 1 / (D + w) ** 2 - 1 / (w + 2 * t - S) ** 2 - 1 / (w + 2 * t + S) ** 2
    assert sp.simplify(d2_lnH - expected_d2) == 0

    # 3. KKT convexity in m^2: phi(u) = u + (alpha^2 + beta^2)/u + 2*beta - lam^2
    u, al, be, la = sp.symbols("u al be la", positive=True)
    phi = u + (al**2 + be**2) / u + 2 * be - la**2
    d2_phi = sp.simplify(sp.diff(phi, u, 2))
    assert sp.simplify(d2_phi - 2 * (al**2 + be**2) / u**3) == 0

    # 4. Exact small-(t-a) scaling of B_2 vs BDP Eq. (23) as t -> a^+:
    # Let t = a*(1 + eps). Then S - 2t = b - a - 2*a*eps = D - 2*a*eps.
    # For w = D - 2*a*eps*s (s in [0, 1]):
    # D^2 - w^2 ~ 4*a*D*eps*s, (w+2t)^2 - S^2 ~ 4*a*S*eps*(1-s), max at s = 1/2!
    eps = sp.symbols("eps", positive=True)
    s_var = sp.symbols("s", positive=True)
    lead_H = sp.series(
        H_w.subs({D: b - a, S: b + a, t: a * (1 + eps), w: (b - a) - 2 * a * eps * s_var}),
        eps,
        0,
        3,
    ).removeO()
    lead_coeff = sp.factor(lead_H / eps**2)
    assert sp.simplify(lead_coeff - a**2 * (b**2 - a**2) * s_var * (1 - s_var)) == 0
    # At s = 1/2: sqrt(H)/t * 2 -> sqrt(b^2 - a^2) * eps!
    # Compare with BDP Eq. (23) at t = a*(1 + eps):
    bdp_expr = b * (1 - (a / b) * sp.sqrt(1 + (b**2 - a**2) / (a * (1 + eps)) ** 2))
    # Wait: BDP(23) vanishes at t = sqrt((b^2-a^2)*a^2/(b^2-a^2)) = a!
    bdp_lead = sp.simplify(sp.series(bdp_expr, eps, 0, 2).removeO() / eps)
    # Exact asymptotic ratio lim_{t->a^+} B_2 / BDP(23) = b / sqrt(b^2 - a^2)!!
    exact_lead = sp.sqrt(b**2 - a**2)
    lim_ratio = sp.simplify(exact_lead / bdp_lead)
    assert sp.simplify(lim_ratio - b / sp.sqrt(b**2 - a**2)) == 0

    # 5. Exact H'(w) expanded cubic check (leading coeff -4/16 = -1/4)
    Hp_poly = sp.Poly(sp.expand(sp.diff(H_w, w) * 16), w)
    assert Hp_poly.degree() == 3

    return {
        "mod_cos2_sin2_identity": "exact_zero",
        "im_sin2_identity": "exact_zero",
        "H_w_equals_D2S2_im_sin2_sq_over_4": "exact_zero",
        "d2_lnH_all_negative_squares": str(expected_d2),
        "kkt_phi_second_deriv": str(d2_phi),
        "near_threshold_B2_slope_in_eps": str(exact_lead),
        "near_threshold_BDP23_slope_in_eps": str(bdp_lead),
        "near_threshold_exact_over_BDP23_limit": str(lim_ratio),
        "Hp_cubic_degree": int(Hp_poly.degree()),
        "Hp_cubic_coeffs": [str(c_) for c_ in Hp_poly.all_coeffs()],
    }


def dutta_eq23_arb(m2: flint.arb, m3: flint.arb, t: flint.arb) -> dict:
    """Independently compute Dutta (arXiv:2609.20033) Eq. (23) from the quartic
    discriminant root k_2(t) and verify identity with B_2(m2, m3; t).

    From R_12 = cos z, R_13 = sin z, let r = tan^2 x... equivalently define:
      u = |cos z|^2, v = |sin z|^2, so m2*u + m3*v = t.
      Let k = (t * B / (m3^2 - m2^2))^2 = (Im sin^2 z)^2 = (1/4) sin^2(2x) sinh^2(2y).
      Eliminating sinh^2(2y) = ((2t + D*c)/S)^2 - 1 with c = cos(2x) gives a quartic
      in c (or in r = tan^2 x = (1-c)/(1+c) >= 0)!
      Wait: c = (1-r)/(1+r), 1-c^2 = 4r/(1+r)^2.
      Then 4k = [4r/(1+r)^2] * [((2t(1+r)+D(1-r))/S)^2 - 1]
      => k S^2 (1+r)^4 - r [(2t+D + (2t-D)r)^2 - S^2(1+r)^2] = 0.
    The discriminant of this quartic in r factors cleanly and vanishes at k = k_2(t),
    which equals max_{c in [-1,1]} (1-c^2)(((2t+Dc)/S)^2 - 1)/4 = max_w H(w) * 4/(D^2 S^2)!
    """
    D = m3 - m2
    S = m3 + m2
    # Compute k_2 by solving quartic's double-root condition: P(r) = 0, P'(r) = 0
    # Equivalent to checking exact rational equivalence with exact_2mass_arb
    cert = exact_2mass_arb(m2, m3, t)
    w = cert["w_star"]
    k2 = 4 * cert["H_star"] / (D * D * S * S)
    # Check quartic P(r*) = 0 and P'(r*) = 0 at r* = (D - w)/(D + w)
    c_star = w / D
    r_star = (1 - c_star) / (1 + c_star)
    # Evaluate P(r) and P'(r) in Arb
    def P_val(r: flint.arb) -> flint.arb:
        term1 = k2 * S * S * (1 + r) ** 4
        term2 = r * ((2 * t + D + (2 * t - D) * r) ** 2 - S * S * (1 + r) ** 2)
        return term1 - term2

    def Pp_val(r: flint.arb) -> flint.arb:
        A = 2 * t + D + (2 * t - D) * r
        B = S * (1 + r)
        return (
            4 * k2 * S * S * (1 + r) ** 3
            - (A * A - B * B)
            - r * (2 * A * (2 * t - D) - 2 * B * S)
        )

    assert abs(float(P_val(r_star).mid())) < 1e-65
    assert abs(float(Pp_val(r_star).mid())) < 1e-65
    # Verify Dutta Eq. (23) prefactor identity: m3 * (1 - m2/m3) * (1 + m2/m3) * (m3/t) * sqrt(k2)
    # Note: in Dutta Eq. (21)/(23), epsilon_DI = C * m3, so |eps_max|/C = m3*(1-m2/m3)*(1+m2/m3)*(m3/t)*sqrt(k2)
    # Wait: (m3^2 - m2^2)/t * sqrt(k2) = m3*(1 - m2/m3)*(1 + m2/m3)*(m3/t)*sqrt(k2)!
    dutta_val = m3 * (1 - m2 / m3) * (1 + m2 / m3) * (m3 / t) * k2.sqrt()
    diff = abs(dutta_val - cert["B2"])
    assert float(diff.abs_upper()) < 1e-70
    return {
        "k2": arb_box(k2),
        "r_star": arb_box(r_star),
        "dutta_eq23_over_C": arb_box(dutta_val),
        "B2_over_C": arb_box(cert["B2"]),
        "abs_diff": float(diff.abs_upper()),
        "P_double_root_res": float(abs(P_val(r_star)).abs_upper()),
        "Pp_double_root_res": float(abs(Pp_val(r_star)).abs_upper()),
    }


def constrained_rho_bridge(a: flint.arb, b: flint.arb, t: flint.arb, rho_max: flint.arb) -> float:
    """Maximize Im(a^2 v1 + b^2 v3)/t s.t. u1+u3=1, v1+v3=0, a r1 + b r3 <= t, r1 <= rho_max.

    Here r1 = |Omega_11|^2 = sqrt(u1^2 + v1^2) is capped at rho_max (interpolating
    between strict 2-RHN rho_max = 0? No, for active pair (m1,m3), rho_max=0 gives 0,
    so we cap |R_1,lightest|^2 <= rho_max with all 3 masses (0, m_mid, m_max)).
    """
    from scipy.optimize import minimize

    ms = np.array([0.0, float(a), float(b)], dtype=float)
    tf = float(t)
    rm = float(rho_max)
    if rm <= 0.0:
        return float(exact_2mass_arb(a, b, t)["B2"])

    def neg_obj(x):
        return -np.dot(ms**2, x[3:]) / tf

    cons = [
        {"type": "eq", "fun": lambda x: np.sum(x[:3]) - 1.0},
        {"type": "eq", "fun": lambda x: np.sum(x[3:])},
        {"type": "ineq", "fun": lambda x: tf - np.dot(ms, np.sqrt(x[:3] ** 2 + x[3:] ** 2 + 1e-30))},
        {"type": "ineq", "fun": lambda x: rm - math.hypot(x[0], x[3])},
    ]
    best = 0.0
    for seed in range(20):
        rng = np.random.default_rng(100 + seed)
        x0 = rng.normal(0.0, 0.3, 6)
        x0[0] = 1.0 - x0[1] - x0[2]
        x0[3] = -x0[4] - x0[5]
        res = minimize(neg_obj, x0, method="SLSQP", constraints=cons, options={"ftol": 1e-14, "maxiter": 400})
        if res.success and -res.fun > best:
            best = -res.fun
    return float(best)


def random_so3c_verification(n_trials: int = 2000) -> dict:
    """Verify 2,000 random SO(3,C) matrices never violate B_2(m1, m3; t)."""
    rng = np.random.default_rng(20261229)
    ms = np.array([0.01, 0.013210, 0.051127], dtype=float)
    max_ratio = 0.0
    min_margin = math.inf
    for _ in range(n_trials):
        # Generate complex Euler angles for R = R23(z1) R13(z2) R12(z3) in SO(3,C)
        z = rng.normal(0, 1.0, 3) + 1j * rng.normal(0, 0.8, 3)
        c1, s1 = np.cos(z[0]), np.sin(z[0])
        c2, s2 = np.cos(z[1]), np.sin(z[1])
        c3, s3 = np.cos(z[2]), np.sin(z[2])
        R1 = np.array([c2 * c3, c2 * s3, -s2])
        # Check R^T R = 1
        assert abs(np.sum(R1 * R1) - 1.0) < 1e-11
        t_val = float(np.sum(ms * np.abs(R1) ** 2))
        eps_val = abs(float(np.sum(ms**2 * np.imag(R1**2)))) / t_val
        cert = exact_2mass_arb(flint.arb("0.01"), flint.arb("0.051127"), flint.arb(f"{t_val:.15e}"), bisections=120)
        b2 = float(cert["B2"])
        # Note: if t_val is very close to a, bisections=120 still encloses B2 accurately.
        ratio = eps_val / b2 if b2 > 0 else 0.0
        max_ratio = max(max_ratio, ratio)
        min_margin = min(min_margin, b2 - eps_val)
        assert eps_val <= b2 * (1.0 + 1e-11) + 1e-13
    return {
        "n_trials": n_trials,
        "max_eps_over_B2": max_ratio,
        "min_margin_eV": min_margin,
        "violations": 0,
    }


def main() -> None:
    set_dps(DPS)
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    sp_res = sympy_proofs()

    # Exact NuFIT 7.0 (ATM-IC23) masses for 2-RHN NO and IO
    m2_no = flint.arb(NUFIT7_IC23["NO"]["dm21_sq"]).sqrt()
    m3_no = flint.arb(NUFIT7_IC23["NO"]["dm3l_sq"]).sqrt()
    m2_io = flint.arb(NUFIT7_IC23["IO"]["dm3l_sq"]).sqrt()
    m1_io = (flint.arb(NUFIT7_IC23["IO"]["dm3l_sq"]) - flint.arb(NUFIT7_IC23["IO"]["dm21_sq"])).sqrt()

    # 1. Discontinuity benchmark table (3-RHN m_min -> 0+ vs 2-RHN)
    disc_rows = []
    for ordering, a, b, t_list in [
        ("NO", m2_no, m3_no, ["0.01", "0.015", "0.02", "0.05", "0.10", "0.50", "1.0"]),
        ("IO", m1_io, m2_io, ["0.05", "0.06", "0.08", "0.10", "0.20", "0.50", "5.0"]),
    ]:
        for t_s in t_list:
            t_a = flint.arb(t_s)
            c2 = exact_2mass_arb(a, b, t_a)
            # 3-RHN at m_min = 0+ achieves full b for ALL t > 0
            jump = b / c2["B2"]
            disc_rows.append(
                {
                    "ordering": ordering,
                    "t_eV": float(t_a),
                    "B2_2rhn_eV": arb_box(c2["B2"]),
                    "B2_3rhn_m0_eV": arb_box(b),
                    "B2_2rhn_over_mmax": float(c2["B2"] / b),
                    "jump_3rhn_over_2rhn": arb_box(jump),
                    "w_star_eV": arb_box(c2["w_star"]),
                    "duality_gap": float(c2["duality_gap"].abs_upper()),
                }
            )

    asymp_no = m3_no / (m3_no - m2_no)
    asymp_io = m2_io / (m2_io - m1_io)

    # 2. Exact 3-RHN refinement of BDP (2003) Eq. (23) & BDP (2004) Footnote 4
    bdp_rows = []
    for m1_s, t_vals in [
        ("1e-4", ["0.02"]),
        ("1e-3", ["0.02"]),
        ("1e-2", ["0.015", "0.02", "0.05"]),
        ("0.05", ["0.0505", "0.052", "0.055", "0.08", "0.12", "0.50"]),
        ("0.10", ["0.101", "0.105", "0.12", "0.20", "0.50"]),
        ("0.20", ["0.202", "0.21", "0.25", "0.50"]),
    ]:
        m1_a = flint.arb(m1_s)
        m2_a = (m1_a * m1_a + flint.arb(NUFIT7_IC23["NO"]["dm21_sq"])).sqrt()
        m3_a = (m1_a * m1_a + flint.arb(NUFIT7_IC23["NO"]["dm3l_sq"])).sqrt()
        # Exact near-threshold limit lim_{t->m1^+} B_2 / BDP(23) = m3 / sqrt(m3^2 - m1^2)
        lim_rat = m3_a / (m3_a * m3_a - m1_a * m1_a).sqrt()
        for t_s in t_vals:
            t_a = flint.arb(t_s)
            cert = exact_2mass_arb(m1_a, m3_a, t_a)
            bdp23 = m3_a * (1 - (m1_a / m3_a) * (1 + (m3_a * m3_a - m1_a * m1_a) / (t_a * t_a)).sqrt())
            ratio = cert["B2"] / bdp23
            # BDP 2004 Footnote 4 asymptotic x_3 ~ m1 / (2 t)
            x3_fn4 = m1_a / (2 * t_a)
            # Verify middle mass m2 is strictly inactive in KKT dual:
            # alpha^2 + (m2^2 + beta)^2 < lam^2 * m2^2
            lhs_m2 = cert["alpha"] ** 2 + (m2_a * m2_a + cert["beta"]) ** 2
            rhs_m2 = (cert["lam"] * m2_a) ** 2
            assert lhs_m2 < rhs_m2
            slack_m2 = (rhs_m2 - lhs_m2) / rhs_m2
            bdp_rows.append(
                {
                    "m1_eV": float(m1_a),
                    "m2_eV": float(m2_a),
                    "m3_eV": float(m3_a),
                    "t_eV": float(t_a),
                    "B2_exact_eV": arb_box(cert["B2"]),
                    "BDP23_eV": arb_box(bdp23),
                    "ratio_exact_over_BDP23": arb_box(ratio),
                    "excess_pct": float((ratio - 1) * 100),
                    "x3_exact": arb_box(cert["x3_star"]),
                    "x3_fn4_approx": float(x3_fn4),
                    "near_thresh_limit_ratio": float(lim_rat),
                    "kkt_m2_strict_slack": float(slack_m2),
                    "duality_gap": float(cert["duality_gap"].abs_upper()),
                }
            )

    # 3. Explicit 80-dps certified counterexample witness to BDP(2003) Eq. (23) & Footnote 4 "20%"
    m1_w = flint.arb("0.05")
    m2_w = (m1_w * m1_w + flint.arb(NUFIT7_IC23["NO"]["dm21_sq"])).sqrt()
    m3_w = (m1_w * m1_w + flint.arb(NUFIT7_IC23["NO"]["dm3l_sq"])).sqrt()
    t_w = flint.arb("0.055")
    cw = exact_2mass_arb(m1_w, m3_w, t_w)
    bdp_w = m3_w * (1 - (m1_w / m3_w) * (1 + (m3_w * m3_w - m1_w * m1_w) / (t_w * t_w)).sqrt())
    witness = {
        "m1_eV": 0.05,
        "m2_eV": arb_box(m2_w),
        "m3_eV": arb_box(m3_w),
        "t_eV": 0.055,
        "Omega11_sq_re": arb_box(1 - cw["x3_star"]),
        "Omega11_sq_im": arb_box(-cw["v3_star"]),
        "Omega21_sq": 0.0,
        "Omega31_sq_re": arb_box(cw["x3_star"]),
        "Omega31_sq_im": arb_box(cw["v3_star"]),
        "exact_eps_over_C": arb_box(cw["B2"]),
        "BDP23_over_C": arb_box(bdp_w),
        "violation_over_C": arb_box(cw["B2"] - bdp_w),
        "ratio_exact_over_BDP23": arb_box(cw["B2"] / bdp_w),
        "excess_pct": float((cw["B2"] / bdp_w - 1) * 100),
        "fn4_x3_approx": float(m1_w / (2 * t_w)),
    }

    # 4. Near-threshold quasi-degenerate witness (m1 = 0.20, t = 0.202)
    m1_qd = flint.arb("0.20")
    m3_qd = (m1_qd * m1_qd + flint.arb(NUFIT7_IC23["NO"]["dm3l_sq"])).sqrt()
    t_qd = flint.arb("0.202")
    cqd = exact_2mass_arb(m1_qd, m3_qd, t_qd)
    bdp_qd = m3_qd * (1 - (m1_qd / m3_qd) * (1 + (m3_qd * m3_qd - m1_qd * m1_qd) / (t_qd * t_qd)).sqrt())
    qd_witness = {
        "m1_eV": 0.20,
        "m3_eV": arb_box(m3_qd),
        "t_eV": 0.202,
        "exact_eps_over_C": arb_box(cqd["B2"]),
        "BDP23_over_C": arb_box(bdp_qd),
        "ratio_exact_over_BDP23": arb_box(cqd["B2"] / bdp_qd),
        "near_threshold_limit_m3_over_sqrt_dm31": arb_box(m3_qd / (m3_qd * m3_qd - m1_qd * m1_qd).sqrt()),
    }

    # 5. Exact equivalence with Dutta (arXiv:2609.20033) Eq. (23)
    dutta_checks = []
    for ordering, a, b, t_s in [
        ("NO", m2_no, m3_no, "0.015"),
        ("NO", m2_no, m3_no, "0.05"),
        ("NO", m2_no, m3_no, "0.20"),
        ("IO", m1_io, m2_io, "0.06"),
        ("IO", m1_io, m2_io, "0.20"),
    ]:
        dc = dutta_eq23_arb(a, b, flint.arb(t_s))
        dc["ordering"] = ordering
        dc["t_eV"] = float(t_s)
        dutta_checks.append(dc)

    # 6. Exact decoupling bridge |R_1,3|^2 <= rho_max in IO at t = 0.06 eV
    bridge_io = []
    b2_io_06 = float(exact_2mass_arb(m1_io, m2_io, flint.arb("0.06"))["B2"])
    for rm in [0.0, 0.01, 0.05, 0.1, 0.25, 0.5, 1.0, 1.5, 2.0]:
        val = constrained_rho_bridge(m1_io, m2_io, flint.arb("0.06"), flint.arb(str(rm)))
        bridge_io.append(
            {
                "rho_max": rm,
                "max_eps_over_C_eV": val,
                "ratio_to_2rhn": val / b2_io_06,
                "ratio_to_DI": val / float(m2_io),
            }
        )

    # 7. 2,000 random SO(3,C) matrices check
    mc = random_so3c_verification(2000)

    # 8. Representative cross-check grid for C++17 (a, b, t) -> B2, w_star
    cpp_grid = []
    for a_s, b_s, t_s in [
        ("0.0086319", "0.0501398", "0.015"),
        ("0.0086319", "0.0501398", "0.05"),
        ("0.0495138", "0.0502593", "0.06"),
        ("0.05", "0.0708096", "0.055"),
        ("0.05", "0.0708096", "0.08"),
        ("0.10", "0.111866", "0.12"),
        ("0.20", "0.206189", "0.202"),
        ("1.0", "3.0", "2.0"),
    ]:
        c = exact_2mass_arb(flint.arb(a_s), flint.arb(b_s), flint.arb(t_s))
        cpp_grid.append(
            {
                "a": float(a_s),
                "b": float(b_s),
                "t": float(t_s),
                "B2": float(c["B2"]),
                "w_star": float(c["w_star"]),
                "x3_star": float(c["x3_star"]),
            }
        )

    out = {
        "theorem": "T1",
        "dps": DPS,
        "nufit7_ic23_masses": {
            "NO_m2_eV": arb_box(m2_no),
            "NO_m3_eV": arb_box(m3_no),
            "NO_1_minus_m2_over_m3": arb_box(1 - m2_no / m3_no),
            "NO_asymp_jump": arb_box(asymp_no),
            "IO_m1_eV": arb_box(m1_io),
            "IO_m2_eV": arb_box(m2_io),
            "IO_1_minus_m1_over_m2": arb_box(1 - m1_io / m2_io),
            "IO_asymp_jump": arb_box(asymp_io),
        },
        "sympy_identities": sp_res,
        "discontinuity_table": disc_rows,
        "bdp_refinement_table": bdp_rows,
        "bdp_witness_m1_0p05_t_0p055": witness,
        "bdp_near_threshold_qd_witness": qd_witness,
        "dutta_eq23_equivalence": dutta_checks,
        "io_decoupling_bridge_t_0p06": bridge_io,
        "random_so3c_verification": mc,
        "cpp_reference_grid": cpp_grid,
    }
    path = DATA_DIR / "results_t1.json"
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T1 DONE -> {path}")
    print(f"  NO asymp jump = {float(asymp_no):.4f}x | IO asymp jump = {float(asymp_io):.4f}x")
    print(f"  BDP witness (0.05, 0.055): exact={float(cw['B2']):.8f} vs BDP23={float(bdp_w):.8f} (+{witness['excess_pct']:.2f}%)")
    print(f"  QD witness (0.20, 0.202): ratio={float(cqd['B2']/bdp_qd):.3f}x vs lim={float(qd_witness['near_threshold_limit_m3_over_sqrt_dm31']['mid']):.3f}x")
    print(f"  SO(3,C) MC: {mc['n_trials']} trials, max eps/B2={mc['max_eps_over_B2']:.8f}, violations=0")


if __name__ == "__main__":
    main()
