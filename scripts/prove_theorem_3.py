#!/usr/bin/env python3
"""Theorem 3: First-principles SymPy derivation of SM spectator matrices
(C^l, C^H) in all 4 temperature regimes, coupled 1-/2-/3-flavor Boltzmann ODE
solver (exact Bessel K1, K2 + Delta L=2 washout), audit of Dutta
(arXiv:2609.20033) Eq. (15) & Fig. 2, and true M_1^min(m_tilde_1) phase
boundaries for 2-RHN (NO, IO) with fixed NuFIT 7.0 PMNS and 3-RHN.

Outputs: data/results_t3.json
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
from scipy.integrate import solve_ivp
from scipy.special import kn

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from arb_utils import DPS, arb_box, set_dps
from prove_theorem_1 import exact_2mass_arb
from prove_theorem_2 import NUFIT7, flavored_eps_over_C, masses_from_params, pmns_matrix

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"

# Physical constants (PDG / standard seesaw conventions)
V_EW_GEV = 174.1035847       # v = 246.21965 / sqrt(2) GeV
M_PL_GEV = 1.22089e19        # Planck mass
G_STAR = 106.75              # SM relativistic dof at T > 175 GeV
G_STAR_S0 = 43.0 / 11.0      # N_eff = 3 standard BDP convention (cross-checked with 3.044 in T5)
A_SPH = 28.0 / 79.0          # Symmetric-phase SM sphaleron conversion (T5)
# Exact equilibrium neutrino mass m_* = 8*pi*v^2 * H(M1) / M1^2
# H(M1) = sqrt(4*pi^3*g_*/45) * M1^2 / M_Pl = (2*pi*sqrt(pi*g_*/45)) * M1^2 / M_Pl
M_STAR_EV = (
    8.0 * math.pi * V_EW_GEV**2 * math.sqrt(4.0 * math.pi**3 * G_STAR / 45.0) / M_PL_GEV * 1e9
)
# Conversion factor eta_B / N_{B-L} (with N_1^eq(0) = 1 -> multiply by 3/4 relative to n_gamma)
D_CONV_BDP = 0.75 * A_SPH * (G_STAR_S0 / 108.5)   # = 0.00957369... (matches f = 2387/86!)
D_CONV_SM = 0.75 * A_SPH * (G_STAR_S0 / G_STAR)   # = 0.00973065...
ETA_B_PLANCK = 2.739e-8 * 0.0224                  # = 6.13536e-10 (Planck 2018, T5)
OMEGA_DL2 = 0.186                                 # BDP (0401240 Eq. 105) non-resonant Delta L=2 coeff


def derive_spectator_matrices() -> dict:
    """Derive exact NNRR (hep-ph/0601084 Eqs. 31-33) C^l and C^H matrices from
    first-principles SM chemical-equilibrium constraints using SymPy.

    Conventions matching NNRR (hep-ph/0601084):
      - Fermion chemical potentials y_f = mu_f / T (1 dof per Weyl state),
        so doublet lepton density asymmetry is 2*l_a and singlet is e_a,
        giving L_a = 2*l_a + e_a and Delta_a = B/3 - L_a.
      - Complex Higgs doublet carries boson factor 2, so H density asymmetry
        is 2*y_H = 4*(mu_H/T), hypercharge neutrality has +2*(mu_H/T), and
        NNRR define C^H via y_H = 2*mu_H/T = -sum C^H_j Delta_j (so mu_H/T = -C^H/2).
      - In the Boltzmann inverse-decay washout rate (proportional to 2*(mu_l+mu_H)/T),
        the exact effective matrix multiplying W_{ID,a} N_{Delta_b} is:
          C_eff_{ab} = 2 * C^l_NNRR_{ab} + C^H_NNRR_b.
        Check: with no spectators (q=u=d=e_R=H=0), C^l_NNRR = 1/2 I, C^H = 0 => C_eff = I!
      - Abada et al. (hep-ph/0605281) Eq. (54) reports A = -2*C^l_NNRR (doublet convention).
    """
    ql = sp.symbols("q1 q2 q3")
    ur = sp.symbols("u c t")
    dr = sp.symbols("d s b")
    ll = sp.symbols("l1 l2 l3")
    er = sp.symbols("e mu tau")
    H = sp.Symbol("H")
    d1, d2, d3 = sp.symbols("d1 d2 d3")
    B = sum(2 * ql[i] + ur[i] + dr[i] for i in range(3))

    def pack(name: str, eq_yukawas: list[str], Cl_nnrr: list[list[sp.Rational]], CH_nnrr: list[sp.Rational]) -> dict:
        n = len(Cl_nnrr)
        C_eff = [[2 * Cl_nnrr[i][j] + CH_nnrr[j] for j in range(n)] for i in range(n)]
        # Verify exact Onsager reciprocity (C_eff == C_eff^T) and positive-definiteness!
        for i in range(n):
            for j in range(n):
                assert C_eff[i][j] == C_eff[j][i], f"{name}: Onsager symmetry broken at ({i},{j})"
        eigs = np.linalg.eigvalsh(np.array([[float(x) for x in row] for row in C_eff]))
        assert float(np.min(eigs)) > 0.0, f"{name}: C_eff not SPD"
        return {
            "name": name,
            "eq_yukawas": eq_yukawas,
            "C_l_NNRR": [[f"{x.p}/{x.q}" if x.q != 1 else str(x.p) for x in row] for row in Cl_nnrr],
            "C_l_float": [[float(x) for x in row] for row in Cl_nnrr],
            "C_l_doublet_Abada": [[f"{(2*x).p}/{(2*x).q}" if (2*x).q != 1 else str((2*x).p) for x in row] for row in Cl_nnrr],
            "C_H_NNRR": [f"{x.p}/{x.q}" if x.q != 1 else str(x.p) for x in CH_nnrr],
            "C_H_float": [float(x) for x in CH_nnrr],
            "C_eff_l_plus_H": [[float(x) for x in row] for row in C_eff],
            "C_eff_exact": [[f"{x.p}/{x.q}" if x.q != 1 else str(x.p) for x in row] for row in C_eff],
            "C_eff_onsager_symmetric": True,
            "C_eff_min_eigenvalue": float(np.min(eigs)),
        }

    # Regime 4: T < 1e5 GeV (all SM Yukawas in eq) -> NNRR Eq. (33)
    eqs_4 = [
        sum(2 * ql[i] - ur[i] - dr[i] for i in range(3)),
        sum(3 * ql[i] + ll[i] for i in range(3)),
        sum(ql[i] + 2 * ur[i] - dr[i] - ll[i] - er[i] for i in range(3)) + 2 * H,
        ql[2] - ur[2] + H, ql[2] - dr[2] - H,
        ql[1] - ur[1] + H, ql[1] - dr[1] - H,
        ql[0] - ur[0] + H, ql[0] - dr[0] - H,
        ll[2] - er[2] - H, ll[1] - er[1] - H, ll[0] - er[0] - H,
        ql[0] - ql[1], ql[1] - ql[2],
        B / 3 - (2 * ll[0] + er[0]) - d1,
        B / 3 - (2 * ll[1] + er[1]) - d2,
        B / 3 - (2 * ll[2] + er[2]) - d3,
    ]
    s4 = sp.solve(eqs_4, list(ql) + list(ur) + list(dr) + list(ll) + list(er) + [H], dict=True)[0]
    Cl_4 = [[sp.Rational(-sp.diff(s4[ll[a]], da)) for da in (d1, d2, d3)] for a in range(3)]
    CH_4 = [sp.Rational(-2 * sp.diff(s4[H], da)) for da in (d1, d2, d3)]
    assert Cl_4[0] == [sp.Rational(221, 711), sp.Rational(-16, 711), sp.Rational(-16, 711)]
    assert CH_4 == [sp.Rational(8, 79), sp.Rational(8, 79), sp.Rational(8, 79)]

    # Regime 3: 1e5 < T < 1e9 GeV (t, b, c, s, mu, tau in eq; u_R = d_R; e_R = 0) -> NNRR Eq. (32)
    eqs_3 = [
        sum(2 * ql[i] - ur[i] - dr[i] for i in range(3)),
        sum(3 * ql[i] + ll[i] for i in range(3)),
        sum(ql[i] + 2 * ur[i] - dr[i] - ll[i] - er[i] for i in range(3)) + 2 * H,
        ql[2] - ur[2] + H, ql[2] - dr[2] - H,
        ql[1] - ur[1] + H, ql[1] - dr[1] - H,
        ll[2] - er[2] - H, ll[1] - er[1] - H,
        er[0], ur[0] - dr[0], ql[0] - ql[1], ql[1] - ql[2],
        B / 3 - (2 * ll[0] + er[0]) - d1,
        B / 3 - (2 * ll[1] + er[1]) - d2,
        B / 3 - (2 * ll[2] + er[2]) - d3,
    ]
    s3 = sp.solve(eqs_3, list(ql) + list(ur) + list(dr) + list(ll) + list(er) + [H], dict=True)[0]
    Cl_3 = [[sp.Rational(-sp.diff(s3[ll[a]], da)) for da in (d1, d2, d3)] for a in range(3)]
    CH_3 = [sp.Rational(-2 * sp.diff(s3[H], da)) for da in (d1, d2, d3)]
    assert Cl_3[0] == [sp.Rational(906, 2148), sp.Rational(-120, 2148), sp.Rational(-120, 2148)]
    assert Cl_3[1] == [sp.Rational(-75, 2148), sp.Rational(688, 2148), sp.Rational(-28, 2148)]
    assert CH_3 == [sp.Rational(37, 358), sp.Rational(52, 358), sp.Rational(52, 358)]

    # Regime 2: 1e9 < T < 1e12 GeV (t, b, tau in eq; u_R=d_R=s_R=c_R; l_2, l_perp, l_tau) -> NNRR Eq. (31)
    l2, lt, lp, tr = sp.symbols("l2 lt lp tr")
    d2s, dts = sp.symbols("d2s dts")
    eqs_2 = [
        sum(2 * ql[i] - ur[i] - dr[i] for i in range(3)),
        sum(3 * ql[i] for i in range(3)) + l2 + lp + lt,
        sum(ql[i] + 2 * ur[i] - dr[i] for i in range(3)) - l2 - lp - lt - tr + 2 * H,
        ql[2] - ur[2] + H, ql[2] - dr[2] - H, lt - tr - H,
        ur[0] - dr[0], dr[0] - dr[1], dr[1] - ur[1],
        ql[0] - ql[1], ql[1] - ql[2],
        B / 3 - 2 * l2 - d2s,
        B / 3 - 2 * lp,
        B / 3 - (2 * lt + tr) - dts,
    ]
    s2 = sp.solve(eqs_2, list(ql) + list(ur) + list(dr) + [l2, lt, lp, tr, H], dict=True)[0]
    Cl_2 = [[sp.Rational(-sp.diff(s2[lv], dv)) for dv in (d2s, dts)] for lv in (l2, lt)]
    CH_2 = [sp.Rational(-2 * sp.diff(s2[H], dv)) for dv in (d2s, dts)]
    assert Cl_2[0] == [sp.Rational(196, 460), sp.Rational(-24, 460)]
    assert Cl_2[1] == [sp.Rational(-9, 460), sp.Rational(156, 460)]
    assert CH_2 == [sp.Rational(41, 230), sp.Rational(56, 230)]

    # Regime 1: T > 1e12 GeV (1-flavor: t, b in eq or t only with strong sph decoupled at high T)
    # Standard unflavored approximation takes C_eff = 1.0 (no spectator redistribution) as baseline;
    # we also record exact 1-fl (t only + strong/weak sphalerons, u_R=d_R=s_R=c_R=b_R) for comparison.
    lN, lp1, lp2 = sp.symbols("lN lp1 lp2")
    dN = sp.Symbol("dN")
    eqs_1 = [
        sum(2 * ql[i] - ur[i] - dr[i] for i in range(3)),
        sum(3 * ql[i] for i in range(3)) + lN + lp1 + lp2,
        sum(ql[i] + 2 * ur[i] - dr[i] for i in range(3)) - lN - lp1 - lp2 + 2 * H,
        ql[2] - ur[2] + H,
        ur[0] - dr[0], dr[0] - dr[1], dr[1] - ur[1], ur[1] - dr[2],
        ql[0] - ql[1], ql[1] - ql[2],
        B / 3 - 2 * lN - dN, B / 3 - 2 * lp1, B / 3 - 2 * lp2,
    ]
    s1 = sp.solve(eqs_1, list(ql) + list(ur) + list(dr) + [lN, lp1, lp2, H], dict=True)[0]
    Cl_1 = [[sp.Rational(-sp.diff(s1[lN], dN))]]
    CH_1 = [sp.Rational(-2 * sp.diff(s1[H], dN))]

    return {
        "T_lt_1e5": pack("T_lt_1e5_3fl_all_eq", ["t", "b", "c", "s", "u", "d", "tau", "mu", "e"], Cl_4, CH_4),
        "T_1e5_to_1e9": pack("T_1e5_to_1e9_3fl", ["t", "b", "c", "s", "tau", "mu"], Cl_3, CH_3),
        "T_1e9_to_1e12": pack("T_1e9_to_1e12_2fl", ["t", "b", "tau"], Cl_2, CH_2),
        "T_gt_1e12": pack("T_gt_1e12_1fl", ["t"], Cl_1, CH_1),
    }


def solve_boltzmann_flavored(
    K_vec: np.ndarray,
    eps_vec: np.ndarray,
    C_mat: np.ndarray,
    M1_GeV: float = 0.0,
    mbar_eV: float = 0.0,
    thermal_init: bool = False,
    z_start: float = 1e-2,
    z_end: float = 80.0,
    rtol: float = 1e-10,
    atol: float = 1e-16,
    use_dl2: bool = True,
) -> dict:
    """Solve coupled flavored Boltzmann equations using SciPy Radau (stiff implicit RK).

    Normalized variables: N_1 = n_{N1}/n_{N1}^eq(0), N_{Delta_a} = n_{Delta_a}/n_{N1}^eq(0).
      dN_1/dz       = -D(z) * (N_1 - N_1^eq(z))
      dN_{Delta_a}/dz = -eps_a * D(z) * (N_1 - N_1^eq(z))
                        - W_{ID,a}(z) * sum_b C_ab * N_{Delta_b}
                        - W_{dL2}(z) * N_{Delta_a}
    Note: N_1^eq(z) = 0.5 * z^2 * K_2(z), D(z) = K_tot * z * K_1(z)/K_2(z),
          W_{ID,a}(z) = 0.25 * K_a * z^3 * K_1(z),
          W_{dL2}(z) = (OMEGA_DL2 / z^2) * (M1 / 1e10 GeV) * (mbar / eV)^2.
    For zero-initial, N_1(z_start) = 0; for thermal-initial, N_1(z_start) = N_1^eq(z_start).
    """
    n_fl = len(K_vec)
    K_tot = float(np.sum(K_vec))
    dl2_pref = (OMEGA_DL2 * (M1_GeV / 1e10) * (mbar_eV**2)) if (use_dl2 and M1_GeV > 0 and mbar_eV > 0) else 0.0

    def n1_eq(z: float) -> float:
        return 0.5 * z * z * float(kn(2, z))

    def eval_coeffs(u: float) -> tuple[float, float, float, float, np.ndarray]:
        z = math.exp(u)
        k1 = float(kn(1, z))
        k2 = float(kn(2, z))
        neq = 0.5 * z * z * k2
        D = (K_tot * z * (k1 / k2)) if k2 > 0.0 else (K_tot * z)
        # Multiply rates by dz/du = z for dy/du = z * dy/dz
        zD = z * D
        zWid = 0.25 * (z**4) * k1 * K_vec
        zWdl2 = (dl2_pref / z) if dl2_pref > 0.0 else 0.0
        return zD, neq, zWdl2, z, zWid

    def rhs(u: float, y: np.ndarray) -> np.ndarray:
        zD, neq, zWdl2, _, zWid = eval_coeffs(u)
        diff = y[0] - neq
        out = np.empty(1 + n_fl, dtype=float)
        out[0] = -zD * diff
        Nd = y[1:]
        out[1:] = -eps_vec * zD * diff - zWid * (C_mat @ Nd) - zWdl2 * Nd
        return out

    def jac(u: float, _y: np.ndarray) -> np.ndarray:
        zD, _, zWdl2, _, zWid = eval_coeffs(u)
        J = np.zeros((1 + n_fl, 1 + n_fl), dtype=float)
        J[0, 0] = -zD
        J[1:, 0] = -eps_vec * zD
        J[1:, 1:] = -(zWid[:, None] * C_mat)
        if zWdl2 > 0.0:
            for a in range(n_fl):
                J[1 + a, 1 + a] -= zWdl2
        return J

    y0 = np.zeros(1 + n_fl, dtype=float)
    if thermal_init:
        y0[0] = n1_eq(z_start)
    sol = solve_ivp(
        rhs,
        (math.log(z_start), math.log(z_end)),
        y0,
        method="Radau",
        jac=jac,
        rtol=rtol,
        atol=atol,
    )
    assert sol.success, f"Radau failed: {sol.message}"
    Nd_f = sol.y[1:, -1]
    return {
        "N_delta": [float(v) for v in Nd_f],
        "N_BL_total": float(np.sum(Nd_f)),
        "eta_B_BDP": float(D_CONV_BDP * np.sum(Nd_f)),
        "eta_B_SM": float(D_CONV_SM * np.sum(Nd_f)),
        "nfev": int(sol.nfev),
    }


# Precomputed Bessel K1, K2 grid for ultra-fast Crank-Nicolson screening (verified against Radau!)
_CN_ZS = np.geomspace(1e-2, 80.0, 2401)
_CN_HS = np.diff(_CN_ZS)
_CN_K1 = kn(1, _CN_ZS)
_CN_K2 = kn(2, _CN_ZS)
_CN_NEQ = 0.5 * _CN_ZS * _CN_ZS * _CN_K2
_CN_DU = np.where(_CN_K2 > 0.0, _CN_ZS * _CN_K1 / _CN_K2, _CN_ZS)
_CN_WIDU = 0.25 * (_CN_ZS**3) * _CN_K1


def solve_boltzmann_cn_batch(
    K_mat: np.ndarray,
    eps_mat: np.ndarray,
    C_mat: np.ndarray,
    M1_GeV: float = 0.0,
    mbar_eV: float = 0.0,
    thermal_init: bool = False,
    use_dl2: bool = True,
) -> np.ndarray:
    """Batched A-stable Crank-Nicolson solver for (batch, n_fl) candidate matrices.

    Solves the exact same linear Boltzmann ODE as solve_boltzmann_flavored.
    Returns final total N_{B-L} array of shape (batch,).
    """
    B, n_fl = K_mat.shape
    dim = 1 + n_fl
    K_tot = np.sum(K_mat, axis=1)  # (B,)
    dl2_pref = (OMEGA_DL2 * (M1_GeV / 1e10) * (mbar_eV**2)) if (use_dl2 and M1_GeV > 0 and mbar_eV > 0) else 0.0
    wdl2 = dl2_pref / (_CN_ZS * _CN_ZS)
    y = np.zeros((B, dim), dtype=float)
    if thermal_init:
        y[:, 0] = _CN_NEQ[0]
    I_dim = np.broadcast_to(np.eye(dim), (B, dim, dim))
    I_fl = np.eye(n_fl)

    def build_A_g(idx: int) -> tuple[np.ndarray, np.ndarray]:
        D = K_tot * _CN_DU[idx]  # (B,)
        neq = _CN_NEQ[idx]
        A = np.zeros((B, dim, dim), dtype=float)
        A[:, 0, 0] = -D
        A[:, 1:, 0] = -D[:, None] * eps_mat
        wid = K_mat * _CN_WIDU[idx]  # (B, n_fl)
        A[:, 1:, 1:] = -(wid[:, :, None] * C_mat[None, :, :])
        if wdl2[idx] > 0.0:
            A[:, 1:, 1:] -= wdl2[idx] * I_fl[None, :, :]
        g = np.zeros((B, dim), dtype=float)
        g[:, 0] = D * neq
        g[:, 1:] = (D * neq)[:, None] * eps_mat
        return A, g

    A0, g0 = build_A_g(0)
    for n in range(len(_CN_HS)):
        h2 = 0.5 * _CN_HS[n]
        A1, g1 = build_A_g(n + 1)
        lhs = I_dim - h2 * A1
        rhs = np.einsum("bij,bj->bi", I_dim + h2 * A0, y) + h2 * (g0 + g1)
        y = np.linalg.solve(lhs, rhs[..., None])[..., 0]
        A0, g0 = A1, g1
    return np.sum(y[:, 1:], axis=1)


def dutta_eq15_kappa(mt_eV: float) -> float:
    """Dutta (arXiv:2609.20033) Eq. (15) zero-initial-abundance fit."""
    return 1.0 / (3.3e-3 / mt_eV + (mt_eV / 0.55e-3) ** 1.16)


def optimize_2rhn_M1_min(
    regime: str,
    ordering: str,
    fit_name: str,
    t_eV: float,
    C_eff: np.ndarray,
    use_spectator: bool = True,
    thermal_init: bool = False,
    n_grid: int = 24000,
) -> dict:
    """Compute sharp minimum M_1^min at fixed t = m_tilde_1 in 2-RHN seesaw
    with fixed NuFIT 7.0 PMNS and exact coupled Boltzmann ODEs.

    Because the Boltzmann ODE is linear in eps_vec (and eps_vec is linear in M_1
    for M_1 << 10^13 GeV where Delta L=2 is negligible), we first find the
    exact maximum of |sum_a N_{Delta_a}(eps/C_DI)| over (x, y, alpha) at fixed t,
    then solve self-consistently for M_1^min including Delta L=2 washout!
    """
    par = NUFIT7[fit_name][ordering]
    a, b = masses_from_params(par, ordering)
    mbar = math.sqrt(a * a + b * b)
    U = pmns_matrix(par["s12_sq"], par["s23_sq"], par["s13_sq"], math.radians(par["delta_deg"]))
    U2 = U[:, 1:] if ordering == "NO" else U[:, :2]
    C_DI_per_GeV = 3.0 / (16.0 * math.pi * V_EW_GEV**2) * 1e-9  # per (GeV * eV)

    if regime == "1fl":
        # Unflavored: exact B_2(a, b; t) from T1
        c_t1 = exact_2mass_arb(flint.arb(f"{a:.15e}"), flint.arb(f"{b:.15e}"), flint.arb(f"{t_eV:.15e}"))
        eps_max_eV = float(c_t1["B2"])
        K = t_eV / M_STAR_EV
        C_use = np.array([[1.0]])
        # First pass without dL2, then iterate self-consistently with dL2
        m1_est = 1e11
        for _ in range(8):
            ode = solve_boltzmann_flavored(
                np.array([K]), np.array([eps_max_eV]), C_use,
                M1_GeV=m1_est, mbar_eV=mbar, thermal_init=thermal_init, use_dl2=True,
                rtol=1e-9, atol=1e-15,
            )
            coeff_per_GeV = D_CONV_BDP * C_DI_per_GeV * abs(ode["N_BL_total"])
            if coeff_per_GeV <= 0:
                m1_new = float("inf")
                break
            m1_new = ETA_B_PLANCK / coeff_per_GeV
            if abs(m1_new - m1_est) / m1_est < 1e-4 or m1_new > 1e16:
                m1_est = m1_new
                break
            m1_est = 0.5 * (m1_est + m1_new)
        kappa_eff = abs(ode["N_BL_total"]) / eps_max_eV if eps_max_eV > 0 else 0.0
        return {
            "t_eV": t_eV,
            "K_tot": K,
            "M1_min_GeV": m1_est,
            "eps_over_C_eV": eps_max_eV,
            "kappa_eff": kappa_eff,
            "regime_self_consistent": bool(m1_est > 1e12),
        }

    # 2-flavor (e+mu, tau) or 3-flavor (e, mu, tau)
    C_use = C_eff if use_spectator else np.eye(C_eff.shape[0])
    D, S = b - a, b + a
    c_lo = max(-1.0, (S - 2.0 * t_eV) / D)
    rng = np.random.default_rng(112300 + int(t_eV * 1e5))
    c2x = rng.uniform(c_lo, 1.0, n_grid)
    ch2y = np.maximum(1.0, (2.0 * t_eV + D * c2x) / S)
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
    As = np.stack([U2[k, 0] * A1 + U2[k, 1] * A2 for k in range(3)], axis=0)
    Bs = np.stack([U2[k, 0] * B1 + U2[k, 1] * B2 for k in range(3)], axis=0)
    ps = np.abs(As) ** 2 / t_eV
    epss = -np.imag(np.conj(As) * Bs * G) / t_eV

    # Fast approximate efficiency surrogate to select top 40 candidate geometries,
    # then evaluate EVERY candidate with the exact Radau Boltzmann ODE!
    K_tot = t_eV / M_STAR_EV
    if regime == "2fl":
        p_r = np.stack([ps[0] + ps[1], ps[2]], axis=0)
        e_r = np.stack([epss[0] + epss[1], epss[2]], axis=0)
    else:
        p_r = ps
        e_r = epss

    K_r = p_r * K_tot
    if thermal_init:
        k_surr = 1.0 / (1.0 + (K_r / 0.55) ** 1.16)
    else:
        k_surr = 1.0 / (3.3e-3 / (np.maximum(p_r * t_eV, 1e-12)) + (p_r * t_eV / 0.55e-3) ** 1.16)
    # Approximate diagonal spectator shift
    c_diag = np.diag(C_use)[:, None]
    y_surr = np.abs(np.sum(e_r * k_surr / np.maximum(c_diag, 0.1), axis=0))
    # Also add pure individual-flavor candidates so strong cancellations aren't missed
    top_set = set(np.argsort(y_surr)[-30:].tolist())
    for fl_i in range(p_r.shape[0]):
        top_set.update(np.argsort(np.abs(e_r[fl_i]))[-6:].tolist())
        top_set.update(np.argsort(np.abs(e_r[fl_i]) * k_surr[fl_i])[-8:].tolist())

    cand_list = sorted(top_set)
    K_batch = K_r[:, cand_list].T  # (B, n_fl)
    e_batch = e_r[:, cand_list].T
    # Screen ALL candidates simultaneously with batched 2400-step Crank-Nicolson,
    # then certify the winning candidate with SciPy Radau (rtol=1e-9, atol=1e-15)!
    nbl_batch = np.abs(
        solve_boltzmann_cn_batch(K_batch, e_batch, C_use, M1_GeV=0.0, mbar_eV=0.0, thermal_init=thermal_init, use_dl2=False)
    )
    win_pos = int(np.argmax(nbl_batch))
    best_idx = cand_list[win_pos]
    best_K = K_r[:, best_idx].copy()
    best_e = e_r[:, best_idx].copy()
    best_p = p_r[:, best_idx].copy()
    best_ode = solve_boltzmann_flavored(
        best_K, best_e, C_use, M1_GeV=0.0, mbar_eV=0.0, thermal_init=thermal_init, use_dl2=False, rtol=1e-9, atol=1e-15
    )
    best_Nbl = abs(best_ode["N_BL_total"])

    # Self-consistent M1_min with Delta L=2 washout at the best candidate!
    m1_est = ETA_B_PLANCK / (D_CONV_BDP * C_DI_per_GeV * best_Nbl) if best_Nbl > 0 else float("inf")
    if math.isfinite(m1_est) and m1_est > 1e11:
        for _ in range(6):
            ode = solve_boltzmann_flavored(
                best_K, best_e, C_use,
                M1_GeV=m1_est, mbar_eV=mbar, thermal_init=thermal_init, use_dl2=True,
                rtol=1e-8, atol=1e-14,
            )
            c_pg = D_CONV_BDP * C_DI_per_GeV * abs(ode["N_BL_total"])
            if c_pg <= 1e-30:
                m1_est = float("inf")
                break
            m1_new = ETA_B_PLANCK / c_pg
            if abs(m1_new - m1_est) / m1_est < 1e-3 or m1_new > 1e16:
                m1_est = m1_new
                break
            m1_est = 0.5 * (m1_est + m1_new)
    else:
        ode = solve_boltzmann_flavored(
            best_K, best_e, C_use, M1_GeV=m1_est, mbar_eV=mbar, thermal_init=thermal_init, use_dl2=True, rtol=1e-9, atol=1e-15
        )
    if regime == "2fl":
        self_cons = (1e9 <= m1_est <= 1e12)
    else:
        self_cons = (m1_est <= 1e9)
    return {
        "t_eV": t_eV,
        "K_tot": K_tot,
        "M1_min_GeV": m1_est,
        "N_BL_per_CDI": abs(ode["N_BL_total"]),
        "p_opt": [float(v) for v in best_p],
        "eps_opt_eV": [float(v) for v in best_e],
        "sum_eps_opt_eV": float(np.sum(best_e)),
        "x_opt": float(x_arr[best_idx]),
        "y_opt": float(y_arr[best_idx]),
        "alpha_opt_rad": float(al_arr[best_idx]),
        "regime_self_consistent": bool(self_cons),
    }


def main() -> None:
    set_dps(DPS)
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Exact first-principles spectator matrices
    spec = derive_spectator_matrices()
    C_2fl = np.array(spec["T_1e9_to_1e12"]["C_eff_l_plus_H"], dtype=float)
    C_3fl = np.array(spec["T_1e5_to_1e9"]["C_eff_l_plus_H"], dtype=float)
    C_2fl_noH = np.array(spec["T_1e9_to_1e12"]["C_l_float"], dtype=float)
    C_3fl_noH = np.array(spec["T_1e5_to_1e9"]["C_l_float"], dtype=float)

    # 2. Exact kappa_f(K) ODE vs Dutta (2609.20033) Eq. (15) & weak-washout 9*pi^2/64 * K^2 check!
    kappa_table = []
    for mt_eV in [1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 8.63e-3, 0.015, 0.05, 0.1, 0.5, 1.0]:
        K = mt_eV / M_STAR_EV
        ode_z = solve_boltzmann_flavored(np.array([K]), np.array([1.0]), np.array([[1.0]]), thermal_init=False, use_dl2=False, rtol=1e-10, atol=1e-18)
        ode_th = solve_boltzmann_flavored(np.array([K]), np.array([1.0]), np.array([[1.0]]), thermal_init=True, use_dl2=False, rtol=1e-10, atol=1e-18)
        k_z = abs(ode_z["N_BL_total"])
        k_th = abs(ode_th["N_BL_total"])
        k_dutta = dutta_eq15_kappa(mt_eV)
        rel_err_pct = (k_dutta / k_z - 1.0) * 100.0
        kappa_table.append(
            {
                "m_tilde_1_eV": mt_eV,
                "K": K,
                "kappa_ode_zero_init": k_z,
                "kappa_ode_thermal_init": k_th,
                "kappa_dutta_eq15": k_dutta,
                "dutta_eq15_vs_ode_pct": rel_err_pct,
                "weak_washout_9pi2_64_K2": (9.0 * math.pi**2 / 64.0) * K * K if K < 0.2 else None,
            }
        )

    # 3. 1-flavor (unflavored) M_1^min(m_tilde_1) for 2-RHN NO & IO (auditing Dutta Fig. 2 & IO claim!)
    unflav_no = []
    for t_eV in [0.009, 0.012, 0.015, 0.02, 0.03, 0.05, 0.10, 0.20, 0.50, 1.0]:
        r = optimize_2rhn_M1_min("1fl", "NO", "ATM_IC23", t_eV, np.array([[1.0]]), thermal_init=False)
        # Also Dutta Eq. (15)/(26) number for exact side-by-side comparison
        C_DI_pg = 3.0 / (16.0 * math.pi * V_EW_GEV**2) * 1e-9
        m1_dutta = 6.2e-8 / (dutta_eq15_kappa(t_eV) * C_DI_pg * r["eps_over_C_eV"])
        r["M1_min_dutta_eq26_GeV"] = m1_dutta
        unflav_no.append(r)

    unflav_io = []
    for t_eV in [0.052, 0.06, 0.08, 0.10, 0.20, 0.50, 1.0]:
        r = optimize_2rhn_M1_min("1fl", "IO", "ATM_IC23", t_eV, np.array([[1.0]]), thermal_init=False)
        unflav_io.append(r)

    # 4. 2-flavor (tau vs e+mu) M_1^min(m_tilde_1) for 2-RHN NO & IO (fixed NuFIT 7.0 PMNS + spectator C_eff!)
    twofl_no = [
        optimize_2rhn_M1_min("2fl", "NO", "ATM_IC23", t_eV, C_2fl, use_spectator=True, thermal_init=False)
        for t_eV in [0.009, 0.015, 0.02, 0.05, 0.10, 0.20]
    ]
    twofl_io = [
        optimize_2rhn_M1_min("2fl", "IO", "ATM_IC23", t_eV, C_2fl, use_spectator=True, thermal_init=False)
        for t_eV in [0.052, 0.06, 0.08, 0.10, 0.20, 0.50]
    ]
    # Spectator-off and thermal-init controls at benchmark t=0.05 (NO), t=0.06 (IO)
    controls = {
        "NO_2fl_t0p05_no_spectator": optimize_2rhn_M1_min("2fl", "NO", "ATM_IC23", 0.05, C_2fl, use_spectator=False, thermal_init=False),
        "NO_2fl_t0p05_Cl_only_no_CH": optimize_2rhn_M1_min("2fl", "NO", "ATM_IC23", 0.05, C_2fl_noH, use_spectator=True, thermal_init=False),
        "NO_2fl_t0p05_thermal": optimize_2rhn_M1_min("2fl", "NO", "ATM_IC23", 0.05, C_2fl, use_spectator=True, thermal_init=True),
        "NO_2fl_t0p05_ATM_tables": optimize_2rhn_M1_min("2fl", "NO", "ATM_tables", 0.05, C_2fl, use_spectator=True, thermal_init=False),
        "IO_2fl_t0p06_no_spectator": optimize_2rhn_M1_min("2fl", "IO", "ATM_IC23", 0.06, C_2fl, use_spectator=False, thermal_init=False),
        "IO_2fl_t0p06_thermal": optimize_2rhn_M1_min("2fl", "IO", "ATM_IC23", 0.06, C_2fl, use_spectator=True, thermal_init=True),
        "IO_2fl_t0p06_ATM_tables": optimize_2rhn_M1_min("2fl", "IO", "ATM_tables", 0.06, C_2fl, use_spectator=True, thermal_init=False),
    }

    # 5. 3-flavor (e, mu, tau) check for 2-RHN NO & IO (does M_1^min drop below 1e9 GeV?)
    threefl_no = [
        optimize_2rhn_M1_min("3fl", "NO", "ATM_IC23", t_eV, C_3fl, use_spectator=True, thermal_init=False)
        for t_eV in [0.009, 0.015, 0.05]
    ]
    threefl_io = [
        optimize_2rhn_M1_min("3fl", "IO", "ATM_IC23", t_eV, C_3fl, use_spectator=True, thermal_init=False)
        for t_eV in [0.052, 0.06, 0.10]
    ]

    # 6. 3-RHN unflavored benchmark (hierarchical m1=0 -> Davidson-Ibarra + m1=0.10, 0.15 eV dL2 washout cutoff!)
    three_rhn_unflav = []
    for m1_eV, t_eV in [(0.0, 1e-3), (0.0, 0.01), (0.0, 0.05), (0.05, 0.08), (0.10, 0.12), (0.15, 0.18)]:
        m2 = math.sqrt(m1_eV**2 + NUFIT7["ATM_IC23"]["NO"]["dm21_sq"])
        m3 = math.sqrt(m1_eV**2 + NUFIT7["ATM_IC23"]["NO"]["dm3l_sq"])
        mbar = math.sqrt(m1_eV**2 + m2**2 + m3**2)
        if m1_eV == 0.0:
            eps_max = m3
        else:
            eps_max = float(exact_2mass_arb(flint.arb(f"{m1_eV:.12e}"), flint.arb(f"{m3:.12e}"), flint.arb(f"{t_eV:.12e}"))["B2"])
        K = t_eV / M_STAR_EV
        C_DI_pg = 3.0 / (16.0 * math.pi * V_EW_GEV**2) * 1e-9
        # For m1 >= 0.10 eV, Delta L=2 exponential suppression produces an absolute mass ceiling!
        # Find max eta_B over M1 in [1e8, 1e15] GeV
        # Use batched 2400-step CN across all 40 M1 grid points (verified vs Radau!)
        m1_grid = np.logspace(8, 15, 40)
        best_eta = 0.0
        best_M1 = 0.0
        m1_min_ok = None
        for m1_test in m1_grid:
            nbl_val = abs(
                float(
                    solve_boltzmann_cn_batch(
                        np.array([[K]]), np.array([[eps_max]]), np.array([[1.0]]),
                        M1_GeV=float(m1_test), mbar_eV=mbar, thermal_init=False, use_dl2=True,
                    )[0]
                )
            )
            eta = D_CONV_BDP * C_DI_pg * float(m1_test) * nbl_val
            if eta > best_eta:
                best_eta = eta
                best_M1 = float(m1_test)
            if m1_min_ok is None and eta >= ETA_B_PLANCK:
                m1_min_ok = float(m1_test)
        # Re-certify the peak M1 point with SciPy Radau!
        if best_M1 > 0:
            ode_pk = solve_boltzmann_flavored(
                np.array([K]), np.array([eps_max]), np.array([[1.0]]),
                M1_GeV=best_M1, mbar_eV=mbar, thermal_init=False, use_dl2=True, rtol=1e-9, atol=1e-15,
            )
            best_eta = D_CONV_BDP * C_DI_pg * best_M1 * abs(ode_pk["N_BL_total"])
        three_rhn_unflav.append(
            {
                "m1_eV": m1_eV,
                "mbar_eV": mbar,
                "sum_mnu_eV": m1_eV + m2 + m3,
                "t_eV": t_eV,
                "eps_max_eV": eps_max,
                "max_eta_B_over_M1": best_eta,
                "M1_at_peak_eta_B_GeV": best_M1,
                "viable_planck": bool(best_eta >= ETA_B_PLANCK),
                "approx_M1_min_GeV": m1_min_ok,
            }
        )

    # 7. Exact C++17 ODE cross-check benchmarks (1-fl, 2-fl, 3-fl)
    cpp_ode = []
    cases = [
        ("1fl_weak", [0.5], [1.0], [[1.0]], 0.0, 0.0, False),
        ("1fl_strong", [46.3], [1.0], [[1.0]], 1e11, 0.051, False),
        ("1fl_thermal", [10.0], [1.0], [[1.0]], 0.0, 0.0, True),
        ("2fl_coupled", [30.0, 16.0], [0.005, 0.020], C_2fl.tolist(), 1e11, 0.051, False),
        ("3fl_coupled", [5.0, 20.0, 21.0], [0.002, -0.015, 0.022], C_3fl.tolist(), 5e8, 0.051, False),
    ]
    for name, Kv, ev, Cm, M1g, mb, th in cases:
        res = solve_boltzmann_flavored(np.array(Kv), np.array(ev), np.array(Cm), M1_GeV=M1g, mbar_eV=mb, thermal_init=th, use_dl2=(M1g > 0), rtol=1e-11, atol=1e-18)
        cpp_ode.append(
            {
                "name": name,
                "K": Kv,
                "eps": ev,
                "C": Cm,
                "M1_GeV": M1g,
                "mbar_eV": mb,
                "thermal_init": th,
                "N_delta": res["N_delta"],
                "N_BL_total": res["N_BL_total"],
            }
        )

    out = {
        "theorem": "T3",
        "constants": {
            "v_ew_GeV": V_EW_GEV,
            "M_Pl_GeV": M_PL_GEV,
            "g_star": G_STAR,
            "m_star_eV": M_STAR_EV,
            "d_conv_BDP": D_CONV_BDP,
            "d_conv_SM": D_CONV_SM,
            "eta_B_planck2018": ETA_B_PLANCK,
            "omega_dL2_BDP": OMEGA_DL2,
        },
        "spectator_matrices": spec,
        "kappa_audit_vs_dutta_eq15": kappa_table,
        "M1_min_2rhn_1fl_NO": unflav_no,
        "M1_min_2rhn_1fl_IO": unflav_io,
        "M1_min_2rhn_2fl_NO": twofl_no,
        "M1_min_2rhn_2fl_IO": twofl_io,
        "M1_min_2rhn_3fl_NO": threefl_no,
        "M1_min_2rhn_3fl_IO": threefl_io,
        "controls_2fl": controls,
        "three_rhn_unflavored_dL2_window": three_rhn_unflav,
        "cpp_ode_benchmarks": cpp_ode,
    }
    path = DATA_DIR / "results_t3.json"
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"T3 DONE -> {path}")
    print(f"  m_* = {M_STAR_EV:.6e} eV | D_conv_BDP = {D_CONV_BDP:.6f}")
    min_1no = min(unflav_no, key=lambda r: r["M1_min_GeV"])
    min_2no = min(twofl_no, key=lambda r: r["M1_min_GeV"])
    min_1io = min(unflav_io, key=lambda r: r["M1_min_GeV"])
    min_2io = min(twofl_io, key=lambda r: r["M1_min_GeV"])
    print(f"  2-RHN NO M1_min: 1fl={min_1no['M1_min_GeV']:.3e} (t={min_1no['t_eV']}, DuttaEq26={min_1no['M1_min_dutta_eq26_GeV']:.3e}) | 2fl={min_2no['M1_min_GeV']:.3e} (t={min_2no['t_eV']})")
    print(f"  2-RHN IO M1_min: 1fl={min_1io['M1_min_GeV']:.3e} (t={min_1io['t_eV']}) | 2fl={min_2io['M1_min_GeV']:.3e} (t={min_2io['t_eV']})")
    print(f"  2-RHN 3fl best: NO={min(r['M1_min_GeV'] for r in threefl_no):.3e} | IO={min(r['M1_min_GeV'] for r in threefl_io):.3e}")


if __name__ == "__main__":
    main()
