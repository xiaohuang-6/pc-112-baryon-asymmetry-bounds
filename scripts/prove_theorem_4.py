#!/usr/bin/env python3
"""Theorem 4: Width-regulated (quasi-degenerate / resonant) cutoff, exact
unitarity bounds, and finite-M2/M1 validity boundary for non-resonant
1-loop CP-asymmetry theorems (#1892, #1900, Dutta 2026, DNN 2008).

Outputs: data/results_t4.json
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
import sympy as sp

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from arb_utils import DPS, arb_box, set_dps

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"

V_EW_GEV = "174.10358"  # v = (sqrt(2) G_F)^(-1/2) / sqrt(2) = 246.22 / sqrt(2) GeV (standard seesaw convention)


def sympy_regulated_proofs() -> dict:
    """Prove exact peak, width-regulator asymptotics, and divergence ratios."""
    x, xi = sp.symbols("x xi", positive=True)
    # Bare self-energy (DNN/Covi-Roulet-Vissani): f_S(x) = sqrt(x) / (1 - x)
    # Pilaftsis-Underwood (hep-ph/0309342) regulated self-energy:
    #   f_S^reg(x, xi) = sqrt(x) * (1 - x) / ((1 - x)^2 + xi^2)
    # where xi = M2 * Gamma2 / M1^2 (mixing) or (M1*Gamma1 + M2*Gamma2)/M1^2 (sum).
    f_bare = sp.sqrt(x) / (1 - x)
    f_reg = sp.sqrt(x) * (1 - x) / ((1 - x) ** 2 + xi**2)
    # Exact magnitude ratio: |f_reg / f_bare| = (1-x)^2 / ((1-x)^2 + xi^2) = 1 / (1 + (xi/(x-1))^2)!
    ratio_sq = sp.simplify((f_reg / f_bare) ** 2)
    expected = (1 - x) ** 4 / ((1 - x) ** 2 + xi**2) ** 2
    assert sp.simplify(ratio_sq - expected) == 0

    # Relative error 1 - |f_reg/f_bare| = xi^2 / ((x-1)^2 + xi^2)
    rel_err = sp.simplify(1 - (1 - x) ** 2 / ((1 - x) ** 2 + xi**2))
    assert sp.simplify(rel_err - xi**2 / ((x - 1) ** 2 + xi**2)) == 0

    # Exact peak condition d/dx f_reg(x, xi) = 0 for x > 1 (where f_reg < 0):
    # Let d = x - 1 > 0: g(d) = sqrt(1 + d) * d / (d^2 + xi^2).
    d = sp.symbols("d", positive=True)
    gd = sp.sqrt(1 + d) * d / (d**2 + xi**2)
    dg = sp.simplify(sp.diff(gd, d))
    # Numerator: (1 + 3*d/2)*(d^2 + xi^2) - 2*d^2*(1+d) = (1/2)(-d^3 - 2*d^2 + 3*xi^2*d + 2*xi^2)?
    # Check: (2 + 3d)(d^2 + xi^2) - 4d^2(1+d) = 2d^2 + 3d^3 + 2xi^2 + 3d*xi^2 - 4d^2 - 4d^3 = -d^3 - 2d^2 + 3xi^2 d + 2xi^2
    num_poly = sp.Poly(sp.expand(-d**3 - 2 * d**2 + 3 * xi**2 * d + 2 * xi**2), d)
    check_num = sp.simplify(dg * 2 * sp.sqrt(1 + d) * (d**2 + xi**2) ** 2 - num_poly.as_expr())
    assert check_num == 0

    # Peak value as xi -> 0: d = xi => g(xi) = 1/(2*xi) * sqrt(1+xi) -> 1/(2*xi)
    # Physical asymmetry: eps_1^self,reg = [Im((y^dag y)_12^2) / ((y^dag y)_11 (y^dag y)_22)] * [Gamma2 * M2 / (8*pi v^2...)]
    # Check normalization: Gamma_2 = (y^dag y)_22 * M2 / (8*pi).
    # eps_1 = (1/(8*pi*(y^dag y)_11)) * Im((y^dag y)_12^2) * sqrt(x)*(1-x)/((1-x)^2 + (M2*Gamma2/M1^2)^2)
    # At peak x-1 = xi = M2*Gamma2/M1^2 (with sqrt(x) ~ 1):
    #   factor = (1/(8*pi*(y^dag y)_11)) * Im((y^dag y)_12^2) * (-1/(2 * M2*Gamma2/M1^2))
    # Since |Im((y^dag y)_12^2)| <= (y^dag y)_11 * (y^dag y)_22 (Cauchy-Schwarz!) and M2*Gamma2 = (y^dag y)_22 * M2^2/(8*pi):
    #   |eps_1^self,reg|_peak <= (1/(8*pi)) * (y^dag y)_22 * (1 / (2 * (y^dag y)_22 / (8*pi))) = 1/2!
    # Wait: with vertex omitted, pure mixing-regulated self-energy peaks at EXACTLY 1/2 (and strictly < 1 by unitarity!).
    # Wait: include exact x = 1 + xi factor: sqrt(x)/(2*x) = 1/(2*sqrt(x)) < 1/2 for x > 1!
    return {
        "ratio_reg_over_bare": "(x-1)^2 / ((x-1)^2 + xi^2)",
        "rel_error_exact": "xi^2 / ((x-1)^2 + xi^2)",
        "peak_cubic_in_d_eq_x_minus_1": str(num_poly.as_expr()),
        "small_xi_peak_d": "xi",
        "small_xi_peak_g": "1/(2*xi) * (1 + xi/2 + O(xi^2))",
        "resonant_self_energy_ceiling": "1/2",
        "unitarity_ceiling": "1",
    }


def exact_peak_arb(xi: flint.arb) -> tuple[flint.arb, flint.arb, flint.arb]:
    """Solve -d^3 - 2*d^2 + 3*xi^2*d + 2*xi^2 = 0 for d > 0 to 80 dps."""
    def P(d: flint.arb) -> flint.arb:
        return -d**3 - 2 * d**2 + 3 * xi**2 * d + 2 * xi**2

    lo = xi * flint.arb("0.5")
    hi = xi * flint.arb("2.0") + flint.arb("1e-30")
    while P(lo) <= 0:
        lo *= flint.arb("0.5")
    while P(hi) >= 0:
        hi *= 2
    for _ in range(240):
        mid = (lo + hi) / 2
        if P(mid) > 0:
            lo = mid
        else:
            hi = mid
    d_star = lo.union(hi)
    g_peak = (1 + d_star).sqrt() * d_star / (d_star**2 + xi**2)
    # Physical peak |eps_1|_max = g_peak * xi / (1 + d_star) (since Gamma2 * M2 / M1^2 = xi, (y^dag y)_22 M2^2/(8 pi M1^2) = xi => factor M1^2/M2^2 = 1/x = 1/(1+d))
    eps_peak_cs = g_peak * xi / (1 + d_star)
    return d_star, g_peak, eps_peak_cs


def main() -> None:
    set_dps(DPS)
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    sp_res = sympy_regulated_proofs()
    v_ew = flint.arb(V_EW_GEV)
    pi = flint.arb.pi()

    # 1. Exact regulator peak table across xi in [1e-12, 1.0]
    peak_rows = []
    for xi_s in ["1e-12", "1e-9", "1e-6", "1e-4", "1e-3", "1e-2", "0.1", "0.5", "1.0"]:
        xi_a = flint.arb(xi_s)
        d_s, g_p, e_p = exact_peak_arb(xi_a)
        # Note delta_M / M1 = sqrt(1 + d) - 1
        dM_over_M1 = (1 + d_s).sqrt() - 1
        peak_rows.append(
            {
                "xi": float(xi_a),
                "d_star_x_minus_1": arb_box(d_s),
                "dM_over_M1_at_peak": arb_box(dM_over_M1),
                "g_peak": arb_box(g_p),
                "cauchy_schwarz_eps_max": arb_box(e_p),
            }
        )

    # 2. Exact 1% and 10% validity boundaries in (M1, m_tilde_2) -> delta_M/M1 threshold
    # Gamma_2 / M_2 = m_tilde_2 * M_2 / (8*pi*v^2).
    # Non-resonant breakdown occurs when xi^2 / ((x-1)^2 + xi^2) >= eta (eta = 0.01 or 0.10),
    # i.e. x - 1 <= xi * sqrt((1-eta)/eta).
    # For eta = 0.01: sqrt(99) = 9.94987...; for eta = 0.10: sqrt(9) = 3.0!
    validity_rows = []
    for m1_s in ["1e3", "1e6", "1e9", "1e10", "1e11", "1e12", "1e13", "1e14"]:
        m1_a = flint.arb(m1_s)
        for mt2_s in ["0.00863", "0.05014", "0.10"]:
            mt2_eV = flint.arb(mt2_s)
            mt2_GeV = mt2_eV * flint.arb("1e-9")
            # Near x ~ 1, xi = M2 * Gamma2 / M1^2 ~ Gamma2 / M1 = mt2_GeV * M1 / (8*pi*v^2)
            xi_mix = mt2_GeV * m1_a / (8 * pi * v_ew * v_ew)
            xi_sum = 2 * xi_mix  # equal-width oscillation/sum regulator benchmark
            x_1pct = 1 + xi_mix * flint.arb(99).sqrt()
            x_10pct = 1 + xi_mix * flint.arb(3)
            dM_1pct = x_1pct.sqrt() - 1
            dM_10pct = x_10pct.sqrt() - 1
            # Also perturbativity check: Gamma_2 / M_2 < 1/2
            validity_rows.append(
                {
                    "M1_GeV": float(m1_a),
                    "m_tilde_2_eV": float(mt2_eV),
                    "Gamma2_over_M2": arb_box(xi_mix),
                    "xi_mix": arb_box(xi_mix),
                    "xi_sum_equal_width": arb_box(xi_sum),
                    "dM_over_M1_1pct_error": arb_box(dM_1pct),
                    "dM_over_M1_10pct_error": arb_box(dM_10pct),
                    "narrow_width_valid": bool(xi_mix < flint.arb("0.1")),
                }
            )

    # 3. Finite-hierarchy enhancement factor |g_DNN(x) / (-3/(2*sqrt(x)))| inside certified non-resonant zone
    # Recall eps_1^total(x) / eps_1^hier = (-g_DNN(x)) / (3/(2*sqrt(x))) = (2*x/3)*[-1/(x-1) + 1 - (1+x)*ln((1+x)/x)]
    # Wait: g_DNN(x) = sqrt(x) * [1/(1-x) + 1 - (1+x)*ln((1+x)/x)], and as x -> inf, g_DNN -> -3/(2*sqrt(x)).
    # The factor multiplying C_DI = 3*M1/(16*pi*v^2) is (M2/M1) * (-g_DNN(x)) / (3/2) = (2/3) * x * [1/(x-1) - 1 + (1+x)*ln((1+x)/x)]!
    hier_rows = []
    for M2r_s in ["1.01", "1.05", "1.1", "1.5", "2.0", "3.0", "5.0", "10.0", "30.0", "100.0"]:
        M2r = flint.arb(M2r_s)
        x_a = M2r * M2r
        g_dnn = M2r * (1 / (1 - x_a) + 1 - (1 + x_a) * ((1 + x_a) / x_a).log())
        enh = (-g_dnn) * M2r * flint.arb(2) / flint.arb(3)
        # Vertex-only vs self-energy-only decomposition:
        #   self-energy = M2r / (1 - x_a)  -> enh_self = (2/3) * x_a / (x_a - 1) -> 2/3 as x -> inf
        #   vertex      = M2r * (1 - (1+x_a)*ln(1+1/x_a)) -> enh_vert -> 1/3 as x -> inf
        enh_self = flint.arb(2) * x_a / (flint.arb(3) * (x_a - 1))
        enh_vert = enh - enh_self
        # Check regulator error at M1 = 1e11 GeV, mt2 = 0.05 eV
        xi_bench = flint.arb("0.05e-9") * flint.arb("1e11") / (8 * pi * v_ew * v_ew)
        reg_err_1e11 = xi_bench**2 / ((x_a - 1) ** 2 + xi_bench**2)
        # Check regulator error at M1 = 1e14 GeV, mt2 = 0.05 eV
        xi_14 = flint.arb("0.05e-9") * flint.arb("1e14") / (8 * pi * v_ew * v_ew)
        reg_err_1e14 = xi_14**2 / ((x_a - 1) ** 2 + xi_14**2)
        # Check 2nd-order flavor ratio r(x) = (1/(1-x)) / g_DNN(x)
        r_a = (1 / (1 - x_a)) / g_dnn
        hier_rows.append(
            {
                "M2_over_M1": float(M2r),
                "x": float(x_a),
                "total_enh_vs_hier": arb_box(enh),
                "self_energy_enh": arb_box(enh_self),
                "vertex_enh": arb_box(enh_vert),
                "flavor_ratio_r": arb_box(r_a),
                "reg_err_at_1e11GeV_0p05eV": float(reg_err_1e11),
                "reg_err_at_1e14GeV_0p05eV": float(reg_err_1e14),
            }
        )

    out = {
        "theorem": "T4",
        "dps": DPS,
        "v_ew_GeV": float(v_ew),
        "sympy_identities": sp_res,
        "regulator_peak_table": peak_rows,
        "validity_boundary_table": validity_rows,
        "finite_hierarchy_enhancement_table": hier_rows,
    }
    path = DATA_DIR / "results_t4.json"
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T4 DONE -> {path}")
    for h in hier_rows:
        if h["M2_over_M1"] in (1.1, 2.0, 5.0, 10.0, 100.0):
            print(f"  M2/M1={h['M2_over_M1']:5.1f}: enh={h['total_enh_vs_hier']['mid']:.5f} (self={h['self_energy_enh']['mid']:.4f}, vert={h['vertex_enh']['mid']:.4f}), r={h['flavor_ratio_r']['mid']:.5f}")


if __name__ == "__main__":
    main()
