#!/usr/bin/env python3
"""Theorem 2: Fixed-PMNS flavored CP-asymmetry & ellipsoid atlas in minimal
2-RHN Type-I seesaw using NuFIT 7.0 (arXiv:2612.27390v1, 16 Dec 2026).

Strictly narrows #1892 (Bo Chen, free U in C^{3x2}) by fixing U to the
physical PMNS active columns up to the single physical Majorana phase alpha
and Dirac phase delta_CP, across ATM-IC23, ATM-tables, and 3-sigma envelopes.
Also certifies the #1900 non-convexity / missing-midpoint phenomenon under
fixed PMNS at finite hierarchy (M2/M1 = 2) and quantifies purely-flavored
(sum_beta eps_beta = 0) leptogenesis.

Outputs: data/results_t2.json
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
from scipy.optimize import minimize

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from arb_utils import DPS, arb_box, set_dps

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"

# Visually inspected NuFIT 7.0 (arXiv:2612.27390v1, 16 Dec 2026) Table 2
NUFIT7 = {
    "ATM_IC23": {
        "NO": {
            "s12_sq": 0.3039, "s12_lo": 0.2875, "s12_hi": 0.3212,
            "s23_sq": 0.480,  "s23_lo": 0.441,  "s23_hi": 0.581,
            "s13_sq": 0.02240,"s13_lo": 0.02069,"s13_hi": 0.02400,
            "delta_deg": 207.0,"delta_lo": 117.0,"delta_hi": 406.0,
            "dm21_sq": 7.451e-5, "dm3l_sq": 2.514e-3,
        },
        "IO": {
            "s12_sq": 0.3034, "s12_lo": 0.2872, "s12_hi": 0.3208,
            "s23_sq": 0.553,  "s23_lo": 0.443,  "s23_hi": 0.587,
            "s13_sq": 0.02245,"s13_lo": 0.02086,"s13_hi": 0.02405,
            "delta_deg": 287.0,"delta_lo": 209.0,"delta_hi": 346.0,
            "dm21_sq": 7.438e-5, "dm3l_sq": 2.526e-3,
        },
    },
    "ATM_tables": {
        "NO": {
            "s12_sq": 0.3038, "s12_lo": 0.2874, "s12_hi": 0.3210,
            "s23_sq": 0.480,  "s23_lo": 0.442,  "s23_hi": 0.579,
            "s13_sq": 0.02237,"s13_lo": 0.02065,"s13_hi": 0.02398,
            "delta_deg": 211.0,"delta_lo": 128.0,"delta_hi": 366.0,
            "dm21_sq": 7.449e-5, "dm3l_sq": 2.506e-3,
        },
        "IO": {
            "s12_sq": 0.3034, "s12_lo": 0.2871, "s12_hi": 0.3208,
            "s23_sq": 0.548,  "s23_lo": 0.446,  "s23_hi": 0.581,
            "s13_sq": 0.02244,"s13_lo": 0.02086,"s13_hi": 0.02405,
            "delta_deg": 277.0,"delta_lo": 207.0,"delta_hi": 335.0,
            "dm21_sq": 7.437e-5, "dm3l_sq": 2.505e-3,
        },
    },
}


def masses_from_params(p: dict, ordering: str) -> tuple[float, float]:
    if ordering == "NO":
        return math.sqrt(p["dm21_sq"]), math.sqrt(p["dm3l_sq"])
    return math.sqrt(p["dm3l_sq"] - p["dm21_sq"]), math.sqrt(p["dm3l_sq"])


def pmns_matrix(s12_sq: float, s23_sq: float, s13_sq: float, delta_rad: float) -> np.ndarray:
    s12, c12 = math.sqrt(s12_sq), math.sqrt(1.0 - s12_sq)
    s23, c23 = math.sqrt(s23_sq), math.sqrt(1.0 - s23_sq)
    s13, c13 = math.sqrt(s13_sq), math.sqrt(1.0 - s13_sq)
    em = np.exp(-1j * delta_rad)
    ep = np.exp(1j * delta_rad)
    return np.array(
        [
            [c12 * c13, s12 * c13, s13 * em],
            [-s12 * c23 - c12 * s23 * s13 * ep, c12 * c23 - s12 * s23 * s13 * ep, s23 * c13],
            [s12 * s23 - c12 * c23 * s13 * ep, -c12 * s23 - s12 * c23 * s13 * ep, c23 * c13],
        ],
        dtype=np.complex128,
    )


def loop_ratio_r_arb(x_val: flint.arb) -> tuple[flint.arb, flint.arb, flint.arb]:
    """DNN (0802.2962) Eq. (5.13)-(5.14) SM one-loop functions.

    Term 1 coefficient: g_DNN(x) = sqrt(x) * [1/(1-x) + 1 - (1+x)*ln((1+x)/x)]
    Term 2 coefficient: h_DNN(x) = 1/(1-x)
    Normalized relative ratio r(x) = h_DNN(x) / g_DNN(x) in (0, 1) for x > 1.
    Note: g_DNN(x) < h_DNN(x) < 0 for all x > 1.
    """
    sx = x_val.sqrt()
    g_dnn = sx * (1 / (1 - x_val) + 1 - (1 + x_val) * ((1 + x_val) / x_val).log())
    h_dnn = 1 / (1 - x_val)
    r = h_dnn / g_dnn
    assert 0 < r < 1
    return g_dnn, h_dnn, r


def flavored_eps_over_C(
    U2: np.ndarray, a: float, b: float, x: float, y: float, alpha: float, r: float
) -> tuple[np.ndarray, np.ndarray, float]:
    """Compute normalized flavored asymmetries eps_beta / C_r (beta = e, mu, tau),
    flavor probabilities p_beta, and total effective mass t = m_tilde_1.

    Convention (DNN 0802.2962 Eqs. 5.13-5.14):
      eps_beta = (1 / (8*pi*[lam^dag lam]_11)) * [
          Im(lam*_{b1} (lam^dag lam)_{12} lam_{b2}) * g_DNN(x)
        + Im(lam*_{b1} (lam^dag lam)_{21} lam_{b2}) * h_DNN(x)
      ]
    Factor out C_r = M_1 * (-g_DNN(x)) / (8*pi*v^2) * sqrt(x_ratio) -> wait:
      lam_{b1} = sqrt(M1)/v * A_b, lam_{b2} = sqrt(M2)/v * B_b
      So (lam*_{b1} lam_{b2}) = sqrt(M1 M2)/v^2 * A_b^* B_b
      (lam^dag lam)_{12} = sqrt(M1 M2)/v^2 * (A^dag B)
      (lam^dag lam)_{21} = sqrt(M1 M2)/v^2 * (B^dag A) = sqrt(M1 M2)/v^2 * (A^dag B)^*
      [lam^dag lam]_11 = M1/v^2 * t.
    Therefore:
      eps_beta = (M2 / (8*pi*v^2*t)) * g_DNN(x) * Im(A_b^* B_b * (G + r * G^*))
    With G = A^dag B, and in the hierarchical limit x -> inf:
      g_DNN(x) -> -3/(2*sqrt(x)) = -3*M1/(2*M2), r -> 0,
      so (M2 / (8*pi*v^2)) * g_DNN(x) -> -3*M1/(16*pi*v^2) = -C_DI!
    Thus eps_beta / C_r = -Im(A_b^* B_b * (G + r * G^*)) / t, where
      C_r = (M2 / (8*pi*v^2)) * (-g_DNN(x)) > 0 (equals C_DI = 3*M1/(16*pi*v^2) as x -> inf).
    Check sum over beta:
      sum_b eps_b / C_r = -Im(G * (G + r*G^*)) / t = -Im(G^2) / t (independent of r!).
    With R = [[cos z, sin z], [-sin z, cos z]] (columns of L = U2 diag(sqrt(a), sqrt(b) e^{i alpha/2})):
      A = L [cos z, sin z]^T, B = L [-sin z, cos z]^T
      G = A^dag B = -a cos(z)^* sin(z) + b sin(z)^* cos(z)
      Im(G^2) = -(b^2 - a^2) Im(sin^2 z) => -Im(G^2)/t = +(b^2 - a^2) Im(sin^2 z)/t!
    """
    z = complex(x, y)
    cz, sz = np.cos(z), np.sin(z)
    ea = np.exp(0.5j * alpha)
    A1, A2 = math.sqrt(a) * cz, math.sqrt(b) * ea * sz
    B1, B2 = -math.sqrt(a) * sz, math.sqrt(b) * ea * cz
    A = U2[:, 0] * A1 + U2[:, 1] * A2
    B = U2[:, 0] * B1 + U2[:, 1] * B2
    t = float(np.sum(np.abs(A) ** 2))
    p = (np.abs(A) ** 2) / t
    G = np.vdot(A, B)
    eps = -np.imag(np.conj(A) * B * (G + r * np.conj(G))) / t
    return eps, p, t


def bochen_support_free_U(a: float, b: float, t: float, p: np.ndarray, c: np.ndarray, r: float) -> float:
    """Exact #1892 (Bo Chen) free-U support function max_{z,U: t,p fixed} |sum c_i eps_i| / C_r."""
    from scipy.optimize import minimize_scalar

    if t <= a * (1.0 + 1e-15):
        return 0.0
    m = float(np.dot(p, c))
    s = math.sqrt(max(0.0, float(np.dot(p, (c - m) ** 2))))
    D, S = b - a, b + a
    lo = max(-D, S - 2.0 * t)
    hi = D
    if hi <= lo:
        return 0.0

    def eval_w(w: float) -> float:
        X = max(0.0, (D * D - w * w) * 0.25)
        Y = max(0.0, ((w + 2.0 * t) ** 2 - S * S) * 0.25)
        H = X * Y
        K = a * b * ((1.0 + r) ** 2 * X + (1.0 - r) ** 2 * Y)
        return (2.0 * abs(m) * math.sqrt(H) + s * math.sqrt(K)) / t

    # Coarse grid to bracket global peak on I, then refine to ~1e-14 with Brent bounded search
    ws = np.linspace(lo, hi, 4001)
    X = np.maximum((D * D - ws * ws) * 0.25, 0.0)
    Y = np.maximum(((ws + 2.0 * t) ** 2 - S * S) * 0.25, 0.0)
    vals = (2.0 * abs(m) * np.sqrt(X * Y) + s * np.sqrt(a * b * ((1.0 + r) ** 2 * X + (1.0 - r) ** 2 * Y))) / t
    idx = int(np.argmax(vals))
    w_lo = float(ws[max(0, idx - 2)])
    w_hi = float(ws[min(len(ws) - 1, idx + 2)])
    res = minimize_scalar(lambda w: -eval_w(w), bounds=(w_lo, w_hi), method="bounded", options={"xatol": 1e-14 * max(1.0, D)})
    return max(float(vals[idx]), float(-res.fun))


def sympy_checks() -> dict:
    """Verify exact sign conventions, alpha-independence of t, and G^2 identity."""
    a, b, r = sp.symbols("a b r", positive=True)
    x, y, al = sp.symbols("x y al", real=True)
    z = x + sp.I * y
    cz, sz = sp.cos(z), sp.sin(z)
    # 1. t = |A|^2 independent of alpha (and PMNS U2 since U2^dag U2 = I_2)
    A1 = sp.sqrt(a) * cz
    A2 = sp.sqrt(b) * sp.exp(sp.I * al / 2) * sz
    B1 = -sp.sqrt(a) * sz
    B2 = sp.sqrt(b) * sp.exp(sp.I * al / 2) * cz
    t_raw = (A1 * sp.conjugate(A1) + A2 * sp.conjugate(A2)).rewrite(sp.exp).expand()
    t_tgt = (a * (sp.cosh(2 * y) + sp.cos(2 * x)) / 2 + b * (sp.cosh(2 * y) - sp.cos(2 * x)) / 2).rewrite(sp.exp).expand()
    assert sp.simplify(t_raw - t_tgt) == 0
    # 2. G = A^dag B independent of alpha
    G = sp.simplify(sp.conjugate(A1) * B1 + sp.conjugate(A2) * B2)
    assert sp.diff(G, al) == 0
    # 3. Verify -Im(G*(G + r*G^*)) == (b^2 - a^2) * Im(sin^2 z) identically!
    lhs = sp.expand(sp.im(G * (G + r * sp.conjugate(G))))
    # Substitute exact rational spot-checks to 40 dps:
    for xv, yv, av, bv, rv in [
        (sp.Rational(3, 10), sp.Rational(7, 10), sp.Integer(1), sp.Integer(3), sp.Rational(37, 100)),
        (sp.Rational(11, 10), sp.Rational(-2, 5), sp.Integer(2), sp.Integer(5), sp.Integer(0)),
        (sp.Rational(-4, 5), sp.Rational(6, 5), sp.Rational(86, 10000), sp.Rational(5, 100), sp.Rational(1, 2)),
    ]:
        lv = complex(lhs.subs({x: xv, y: yv, a: av, b: bv, r: rv}).evalf(40))
        rv_val = complex(((bv**2 - av**2) * sp.im(sp.sin(xv + sp.I * yv) ** 2)).evalf(40))
        assert abs(lv + rv_val) < 1e-35
    # Check exact sign directly with high precision!
    xv, yv, av, bv, rv = sp.Rational(3, 10), sp.Rational(7, 10), sp.Rational(1), sp.Rational(3), sp.Rational(37, 100)
    neg_im = -sp.im(G * (G + r * sp.conjugate(G))).subs({x: xv, y: yv, a: av, b: bv, r: rv}).evalf(40)
    pos_im = ((bv**2 - av**2) * sp.im(sp.sin(xv + sp.I * yv) ** 2)).evalf(40)
    assert abs(neg_im - pos_im) < sp.Float("1e-35"), f"Sign mismatch: {neg_im} vs {pos_im}"

    # 4. Also prove Im(G^2) = -(b^2 - a^2) Im(sin^2 z) directly using trig identity:
    # G = -a cz* sz + b sz* cz = ((b-a) Re(sz* cz)) + i ((b+a) Im(sz* cz))
    # Im(G^2) = 2 (b^2-a^2) Re(sz* cz) Im(sz* cz) = (b^2-a^2) Im((sz* cz)^2) ... wait:
    # Let sz* cz = (sin(2x) - i sinh(2y))/2! Check:
    # Im(sz* cz) = -sinh(2y)/2, Re(sz* cz) = sin(2x)/2!
    # So Im(G^2) = 2 (b^2-a^2) (sin(2x)/2)(-sinh(2y)/2) = -(b^2-a^2) sin(2x) sinh(2y)/2 = -(b^2-a^2) Im(sin^2 z)!
    szc = (sp.conjugate(sz) * cz - (sp.sin(2 * x) - sp.I * sp.sinh(2 * y)) / 2).rewrite(sp.exp).expand()
    assert sp.simplify(szc) == 0

    # 5. Purely flavored locus: Im(G^2) = 0 iff sin(2x) = 0 OR sinh(2y) = 0 (real or pi/2-shifted z)
    return {
        "t_alpha_independent": "exact_zero",
        "G_alpha_independent": "exact_zero",
        "sum_eps_equals_total_40dps_err": float(abs(neg_im - pos_im)),
        "sz_conj_cz_identity": "exact_zero",
        "r_term_cancels_in_total_sum": True,
        "purely_flavored_condition": "sin(2*Re(z)) = 0 or Im(z) = 0",
    }


def optimize_fixed_pmns(
    U2: np.ndarray, a: float, b: float, t: float, c_vec: np.ndarray, r: float, n_grid: int = 80000
) -> dict:
    """Global optimization of |sum_b c_b eps_b| / C_r over (x, y, alpha) at fixed (U2, a, b, t, r).

    Note: cosh(2y) = (2t + D cos(2x))/S fixes |y| given x, leaving only 2 angles
    (x in [x_min, pi/2], sign(y), sign(x), alpha in [0, 2*pi))!
    """
    D, S = b - a, b + a
    c_lo = max(-1.0, (S - 2.0 * t) / D)
    rng = np.random.default_rng(1122026)
    c2x = rng.uniform(c_lo, 1.0, n_grid)
    ch2y = np.maximum(1.0, (2.0 * t + D * c2x) / S)
    s2x = np.sqrt(np.maximum(0.0, 1.0 - c2x * c2x)) * rng.choice([-1.0, 1.0], n_grid)
    x_arr = 0.5 * np.arctan2(s2x, c2x)
    y_arr = 0.5 * np.arccosh(ch2y) * rng.choice([-1.0, 1.0], n_grid)
    al_arr = rng.uniform(0.0, 2.0 * math.pi, n_grid)

    z = x_arr + 1j * y_arr
    cz, sz = np.cos(z), np.sin(z)
    ea = np.exp(0.5j * al_arr)
    A1, A2 = math.sqrt(a) * cz, math.sqrt(b) * ea * sz
    B1, B2 = -math.sqrt(a) * sz, math.sqrt(b) * ea * cz
    G = -a * np.conj(cz) * sz + b * np.conj(sz) * cz
    Hfac = G + r * np.conj(G)

    lin = np.zeros(n_grid)
    for k in range(3):
        if c_vec[k] == 0.0:
            continue
        Ak = U2[k, 0] * A1 + U2[k, 1] * A2
        Bk = U2[k, 0] * B1 + U2[k, 1] * B2
        ek = -np.imag(np.conj(Ak) * Bk * Hfac) / t
        lin += c_vec[k] * ek
    abs_lin = np.abs(lin)
    top_idx = np.argsort(abs_lin)[-12:]

    def neg_abs_obj(params):
        cos2x_u, alpha, sy_flag = params[0], params[1], 1.0 if params[2] >= 0 else -1.0
        c2 = c_lo + (1.0 - c_lo) * (0.5 * (1.0 + math.tanh(cos2x_u)))
        c2 = min(1.0, max(c_lo, c2))
        s2_abs = math.sqrt(max(0.0, 1.0 - c2 * c2))
        s2 = s2_abs if params[3] >= 0 else -s2_abs
        xv = 0.5 * math.atan2(s2, c2)
        ch = max(1.0, (2.0 * t + D * c2) / S)
        yv = 0.5 * math.acosh(ch) * sy_flag
        eps, _, _ = flavored_eps_over_C(U2, a, b, xv, yv, alpha, r)
        return -abs(float(np.dot(c_vec, eps)))

    best_val = -1.0
    best_pt = None
    for idx in top_idx:
        # Refine (x, alpha) keeping sign(y), sign(x)
        sy = 1.0 if y_arr[idx] >= 0 else -1.0
        sx = 1.0 if s2x[idx] >= 0 else -1.0
        u0 = (c2x[idx] - c_lo) / max(1e-15, 1.0 - c_lo)
        u0 = min(1.0 - 1e-9, max(1e-9, u0))
        th0 = math.atanh(2.0 * u0 - 1.0)

        def sub_obj(q):
            c2 = c_lo + (1.0 - c_lo) * (0.5 * (1.0 + math.tanh(q[0])))
            c2 = min(1.0, max(c_lo, c2))
            s2 = sx * math.sqrt(max(0.0, 1.0 - c2 * c2))
            xv = 0.5 * math.atan2(s2, c2)
            ch = max(1.0, (2.0 * t + D * c2) / S)
            yv = 0.5 * math.acosh(ch) * sy
            eps, _, _ = flavored_eps_over_C(U2, a, b, xv, yv, q[1], r)
            return -abs(float(np.dot(c_vec, eps)))

        res = minimize(sub_obj, [th0, al_arr[idx]], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-13, "maxiter": 600})
        c2 = c_lo + (1.0 - c_lo) * (0.5 * (1.0 + math.tanh(res.x[0])))
        c2 = min(1.0, max(c_lo, c2))
        s2 = sx * math.sqrt(max(0.0, 1.0 - c2 * c2))
        xv = 0.5 * math.atan2(s2, c2)
        ch = max(1.0, (2.0 * t + D * c2) / S)
        yv = 0.5 * math.acosh(ch) * sy
        eps, p, t_chk = flavored_eps_over_C(U2, a, b, xv, yv, res.x[1], r)
        assert abs(t_chk - t) < 1e-11 * t
        val = abs(float(np.dot(c_vec, eps)))
        if val > best_val:
            best_val = val
            best_pt = (xv, yv, float(res.x[1] % (2 * math.pi)), eps, p)

    xv, yv, al, eps, p = best_pt
    free_U_at_p = bochen_support_free_U(a, b, t, p, c_vec, r)
    # Also compute Abada b*sqrt(p_i) for single-flavor directions
    abada_bound = None
    if int(np.count_nonzero(c_vec)) == 1 and r == 0.0:
        k = int(np.nonzero(c_vec)[0][0])
        abada_bound = b * math.sqrt(float(p[k])) * abs(float(c_vec[k]))
    # Sanity: fixed-PMNS MUST never exceed free-U #1892 bound at the same (t, p)!
    assert best_val <= free_U_at_p * (1.0 + 1e-9) + 1e-12
    return {
        "max_val_eV": best_val,
        "free_U_1892_at_same_p_eV": free_U_at_p,
        "tightening_vs_1892_pct": (1.0 - best_val / free_U_at_p) * 100.0 if free_U_at_p > 0 else 0.0,
        "abada_bound_at_same_p_eV": abada_bound,
        "ratio_vs_abada": best_val / abada_bound if (abada_bound and abada_bound > 0) else None,
        "x_opt": xv,
        "y_opt": yv,
        "alpha_opt_rad": al,
        "p_opt": [float(v) for v in p],
        "eps_opt_eV": [float(v) for v in eps],
    }


def main() -> None:
    set_dps(DPS)
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    sp_res = sympy_checks()

    # Check DNN Eq. (5.13)-(5.14) finite-hierarchy r(x) values in 80-dps Arb
    r_table = []
    for M2_over_M1 in ["1.5", "2", "3", "5", "10", "100"]:
        x_a = flint.arb(M2_over_M1) ** 2
        g_d, h_d, r_a = loop_ratio_r_arb(x_a)
        r_table.append(
            {
                "M2_over_M1": float(M2_over_M1),
                "x": float(x_a),
                "g_DNN": arb_box(g_d),
                "h_DNN": arb_box(h_d),
                "r": arb_box(r_a),
            }
        )
    # Cross-check review #1900 benchmark: M2/M1 = 2 -> r = 0.37115301669...
    _, _, r_m2 = loop_ratio_r_arb(flint.arb(4))
    assert abs(float(r_m2) - 0.37115301669) < 1e-10

    # Fixed-PMNS NuFIT 7.0 flavor atlas (NO and IO, ATM-IC23 and ATM-tables, r = 0 and M2/M1 = 2)
    directions = [
        ("e", np.array([1.0, 0.0, 0.0])),
        ("mu", np.array([0.0, 1.0, 0.0])),
        ("tau", np.array([0.0, 0.0, 1.0])),
        ("e+mu", np.array([1.0, 1.0, 0.0])),
        ("total", np.array([1.0, 1.0, 1.0])),
        ("nnrr31_2fl", np.array([196.0 / 460.0, 196.0 / 460.0, -156.0 / 460.0])),
        ("abada56_2fl", np.array([417.0 / 589.0, 417.0 / 589.0, -390.0 / 589.0])),
    ]
    atlas = []
    for fit_name in ["ATM_IC23", "ATM_tables"]:
        for ordering in ["NO", "IO"]:
            par = NUFIT7[fit_name][ordering]
            a, b = masses_from_params(par, ordering)
            U = pmns_matrix(par["s12_sq"], par["s23_sq"], par["s13_sq"], math.radians(par["delta_deg"]))
            U2 = U[:, 1:] if ordering == "NO" else U[:, :2]
            t_list = [0.02, 0.05] if ordering == "NO" else [0.06, 0.10]
            for t in t_list:
                for M2r, r_val in [("inf", 0.0), ("2", float(r_m2))]:
                    if fit_name == "ATM_tables" and M2r == "2":
                        continue
                    for dname, cvec in directions:
                        res = optimize_fixed_pmns(U2, a, b, t, cvec, r_val, n_grid=60000)
                        # Free-U global max over p too (compare against worst-case p)
                        p_worst_free = max(
                            bochen_support_free_U(a, b, t, np.array(pw), cvec, r_val)
                            for pw in ([1, 0, 0], [0, 1, 0], [0, 0, 1], [0.5, 0.5, 0], [1 / 3, 1 / 3, 1 / 3])
                        )
                        res.update(
                            {
                                "fit": fit_name,
                                "ordering": ordering,
                                "t_eV": t,
                                "M2_over_M1": M2r,
                                "r": r_val,
                                "direction": dname,
                                "free_U_global_p_ref_eV": p_worst_free,
                            }
                        )
                        atlas.append(res)

    # Purely-flavored leptogenesis scan (Im(z) = 0, sum_b eps_b = 0 identically!)
    pf_results = []
    for ordering in ["NO", "IO"]:
        par = NUFIT7["ATM_IC23"][ordering]
        a, b = masses_from_params(par, ordering)
        U = pmns_matrix(par["s12_sq"], par["s23_sq"], par["s13_sq"], math.radians(par["delta_deg"]))
        U2 = U[:, 1:] if ordering == "NO" else U[:, :2]
        # With y = 0, t = a cos^2 x + b sin^2 x ranges in [a, b]
        xs = np.linspace(0.0, math.pi, 360)
        als = np.linspace(0.0, 2.0 * math.pi, 360, endpoint=False)
        max_tau = 0.0
        best_meta = None
        for xv in xs:
            for al in als:
                eps, p, t_val = flavored_eps_over_C(U2, a, b, xv, 0.0, al, 0.0)
                assert abs(float(np.sum(eps))) < 1e-14
                if abs(eps[2]) > max_tau:
                    max_tau = abs(float(eps[2]))
                    best_meta = {
                        "x": float(xv),
                        "alpha": float(al),
                        "t_eV": t_val,
                        "eps_eV": [float(v) for v in eps],
                        "p": [float(v) for v in p],
                        "sum_eps": float(np.sum(eps)),
                    }
        pf_results.append(
            {
                "ordering": ordering,
                "max_abs_eps_tau_eV": max_tau,
                "ratio_to_mmax": max_tau / b,
                "ratio_to_2rhn_unflavored_cap": max_tau / (b - a),
                "witness": best_meta,
            }
        )

    # Fixed-PMNS delta_CP 3-sigma sensitivity for |eps_e|, |eps_tau| at t = 0.05 (NO) / 0.06 (IO)
    delta_scan = []
    for ordering, t_s in [("NO", 0.05), ("IO", 0.06)]:
        par = NUFIT7["ATM_IC23"][ordering]
        a, b = masses_from_params(par, ordering)
        d_lo, d_hi = par["delta_lo"], par["delta_hi"]
        # Sample 13 points across 3-sigma range
        vals_tau = []
        vals_e = []
        for dd in np.linspace(d_lo, d_hi, 9):
            U = pmns_matrix(par["s12_sq"], par["s23_sq"], par["s13_sq"], math.radians(dd))
            U2 = U[:, 1:] if ordering == "NO" else U[:, :2]
            rt = optimize_fixed_pmns(U2, a, b, t_s, np.array([0.0, 0.0, 1.0]), 0.0, n_grid=25000)
            re_ = optimize_fixed_pmns(U2, a, b, t_s, np.array([1.0, 0.0, 0.0]), 0.0, n_grid=25000)
            vals_tau.append(rt["max_val_eV"])
            vals_e.append(re_["max_val_eV"])
        delta_scan.append(
            {
                "ordering": ordering,
                "t_eV": t_s,
                "delta_3sigma_deg": [d_lo, d_hi],
                "eps_tau_min_eV": float(min(vals_tau)),
                "eps_tau_max_eV": float(max(vals_tau)),
                "eps_e_min_eV": float(min(vals_e)),
                "eps_e_max_eV": float(max(vals_e)),
            }
        )

    # Check #1900 non-convexity (missing midpoint) reproduced in 80-dps Arb
    # Benchmark of #1900: a=1, b=3, t=2, p=(1/2,1/2,0), M2/M1=2
    r_1900 = loop_ratio_r_arb(flint.arb(4))[2]
    wK = (1 - r_1900) ** 2 / r_1900
    X_K = (4 - wK * wK) / 4
    Y_K = wK * (8 + wK) / 4
    T_K = (X_K * Y_K).sqrt()
    R_K = (3 * ((1 + r_1900) ** 2 * X_K + (1 - r_1900) ** 2 * Y_K)).sqrt() / 2
    R_0 = (3 * ((1 + r_1900) ** 2 * 1 + (1 - r_1900) ** 2 * 0)).sqrt() / 2
    R_2 = (3 * ((1 + r_1900) ** 2 * 0 + (1 - r_1900) ** 2 * 5)).sqrt() / 2
    gap_1900 = R_K - max(R_0, R_2)
    assert float(gap_1900) > 0.09603

    # Verify r-sign flip violation check (at M2/M1 = 2, flipped sign exceeds bound)
    par_no = NUFIT7["ATM_IC23"]["NO"]
    a_no, b_no = masses_from_params(par_no, "NO")
    U_no = pmns_matrix(par_no["s12_sq"], par_no["s23_sq"], par_no["s13_sq"], math.radians(par_no["delta_deg"]))[:, 1:]
    eps_good, p_good, _ = flavored_eps_over_C(U_no, a_no, b_no, 0.3, 0.4, 0.7, float(r_m2))
    eps_bad, _, _ = flavored_eps_over_C(U_no, a_no, b_no, 0.3, 0.4, 0.7, -float(r_m2))
    # Verify total sum unaffected by r-sign, individual flavors changed!
    assert abs(float(np.sum(eps_good) - np.sum(eps_bad))) < 1e-14
    assert float(np.linalg.norm(eps_good - eps_bad)) > 1e-3

    # C++17 reference checks for PMNS + flavored eps at fixed benchmark point
    cpp_pts = []
    for ordering in ["NO", "IO"]:
        par = NUFIT7["ATM_IC23"][ordering]
        a, b = masses_from_params(par, ordering)
        U = pmns_matrix(par["s12_sq"], par["s23_sq"], par["s13_sq"], math.radians(par["delta_deg"]))
        U2 = U[:, 1:] if ordering == "NO" else U[:, :2]
        for xv, yv, al, rv in [(0.4, 0.6, 1.1, 0.0), (0.4, 0.6, 1.1, float(r_m2))]:
            ep, pv, tv = flavored_eps_over_C(U2, a, b, xv, yv, al, rv)
            cpp_pts.append(
                {
                    "ordering": ordering,
                    "s12_sq": par["s12_sq"],
                    "s23_sq": par["s23_sq"],
                    "s13_sq": par["s13_sq"],
                    "delta_deg": par["delta_deg"],
                    "a": a,
                    "b": b,
                    "x": xv,
                    "y": yv,
                    "alpha": al,
                    "r": rv,
                    "t": tv,
                    "p": [float(v) for v in pv],
                    "eps": [float(v) for v in ep],
                }
            )

    out = {
        "theorem": "T2",
        "dps": DPS,
        "sympy_identities": sp_res,
        "loop_ratio_table": r_table,
        "fixed_pmns_atlas": atlas,
        "purely_flavored_y0_atlas": pf_results,
        "delta_cp_3sigma_scan": delta_scan,
        "review_1900_missing_midpoint_repro": {
            "r": arb_box(r_1900),
            "w_K": arb_box(wK),
            "T_K": arb_box(T_K),
            "R_K": arb_box(R_K),
            "radial_gap": arb_box(gap_1900),
        },
        "r_sign_sensitivity_check": {
            "sum_diff": float(abs(np.sum(eps_good) - np.sum(eps_bad))),
            "flavor_vec_diff_norm": float(np.linalg.norm(eps_good - eps_bad)),
        },
        "cpp_reference_points": cpp_pts,
    }
    path = DATA_DIR / "results_t2.json"
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T2 DONE -> {path}")
    for row in atlas:
        if row["fit"] == "ATM_IC23" and row["M2_over_M1"] == "inf" and row["t_eV"] in (0.05, 0.06):
            print(
                f"  {row['ordering']} t={row['t_eV']} {row['direction']:10s}: fixed={row['max_val_eV']:.6f} vs #1892(same p)={row['free_U_1892_at_same_p_eV']:.6f} (-{row['tightening_vs_1892_pct']:.1f}%)"
            )
    for pf in pf_results:
        print(f"  Purely flavored {pf['ordering']}: max|eps_tau|={pf['max_abs_eps_tau_eV']:.6f} ({pf['ratio_to_2rhn_unflavored_cap']:.2f}x 2RHN unflav cap!)")


if __name__ == "__main__":
    main()
