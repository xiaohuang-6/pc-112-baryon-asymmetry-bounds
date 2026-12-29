#!/usr/bin/env python3
"""Dynamic primary-source audit for PC-112 (zero hardcoded verified booleans).

Splits all entries strictly into:
  - checked_by_calculation: compares published primary-source claims against
    values dynamically read from data/results_t{1..5}.json, flagging discrepancies
    programmatically from numeric tolerances.
  - manual_reading_only: literature metadata/context entries verified by direct
    reading of downloaded PDFs, arXiv abstracts, or HTTP-200 Crossref records.

Outputs: data/audit_report.json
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

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"


def load_json(name: str) -> dict:
    return json.loads((DATA_DIR / name).read_text(encoding="utf-8"))


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    t1 = load_json("results_t1.json")
    t2 = load_json("results_t2.json")
    t3 = load_json("results_t3.json")
    t4 = load_json("results_t4.json")
    t5 = load_json("results_t5.json")

    checks: list[dict] = []

    def add_check(
        cid: str,
        source: str,
        locator: str,
        stated_value: float,
        computed_value: float,
        tol_rel: float,
        unit: str,
        note: str,
    ) -> None:
        if stated_value == 0.0:
            rel_diff = abs(computed_value - stated_value)
        else:
            rel_diff = abs(computed_value - stated_value) / abs(stated_value)
        flagged = bool(rel_diff > tol_rel)
        checks.append(
            {
                "id": cid,
                "category": "checked_by_calculation",
                "source": source,
                "locator": locator,
                "stated_value": stated_value,
                "computed_value": computed_value,
                "rel_diff": rel_diff,
                "rel_diff_pct": rel_diff * 100.0,
                "tolerance_rel": tol_rel,
                "flagged": flagged,
                "unit": unit,
                "note": note,
            }
        )

    # AUD-01: BDP (2003, hep-ph/0302092v2) Eq. (23) vs exact 3-RHN convex-duality bound
    w_bdp = t1["bdp_witness_m1_0p05_t_0p055"]
    add_check(
        "AUD-01",
        "arXiv:hep-ph/0302092v2 (BDP 2003)",
        "Eq. (23), p. 6 PNG inspected",
        stated_value=w_bdp["BDP23_over_C"]["mid"],
        computed_value=w_bdp["exact_eps_over_C"]["mid"],
        tol_rel=0.05,
        unit="eV (eps_1 / C_DI)",
        note="Assuming x_3 = Re(Omega_31^2) = 0 underestimates the true 3-RHN maximum; explicit SO(3,C) witness at (m1, m_tilde_1)=(0.05, 0.055) eV exceeds Eq. (23) by >37%.",
    )

    # AUD-02: BDP (2004, hep-ph/0401240) Footnote 4 'within about 20%' claim
    qd = t1["bdp_near_threshold_qd_witness"]
    add_check(
        "AUD-02",
        "arXiv:hep-ph/0401240 (BDP Ann. Phys. 2005)",
        "p. 37 Footnote 4 PNG inspected",
        stated_value=1.20,
        computed_value=qd["ratio_exact_over_BDP23"]["mid"],
        tol_rel=0.05,
        unit="ratio exact/Eq.(144)",
        note="Footnote 4 states Eq. (144) approximates the QD maximum 'within about 20%' (ratio <= 1.20); near t -> m_1^+, exact/Eq.(144) -> m_3/sqrt(m_3^2-m_1^2), diverging past 4x at m_1=0.20 eV.",
    )

    # AUD-03: Dutta (arXiv:2609.20033v1) Eq. (23) quartic root equivalence (should NOT flag!)
    dc0 = t1["dutta_eq23_equivalence"][1]
    add_check(
        "AUD-03",
        "arXiv:2609.20033v1 (Dutta 2026)",
        "Eq. (23), p. 11",
        stated_value=dc0["B2_over_C"]["mid"],
        computed_value=dc0["dutta_eq23_over_C"]["mid"],
        tol_rel=1e-12,
        unit="eV (eps_1 / C_DI)",
        note="Exact algebraic equivalence confirmed to 80 dps in Arb between Dutta's quartic discriminant root k_2 and #1892's 2*sqrt(H(w))/t.",
    )

    # AUD-04: Dutta (arXiv:2609.20033v1) Eq. (15) kappa_f fit vs exact Boltzmann ODE at m_tilde_1 = 0.015 eV
    k_row_015 = next(r for r in t3["kappa_audit_vs_dutta_eq15"] if abs(r["m_tilde_1_eV"] - 0.015) < 1e-9)
    add_check(
        "AUD-04",
        "arXiv:2609.20033v1 (Dutta 2026)",
        "Eq. (15), p. 8 (vs exact ODE)",
        stated_value=k_row_015["kappa_dutta_eq15"],
        computed_value=k_row_015["kappa_ode_zero_init"],
        tol_rel=0.05,
        unit="dimensionless efficiency kappa_f",
        note="Compares Dutta Eq. (15) fit (which includes Delta L=1 scatterings & thermal corrections from Giudice et al.) against pure inverse-decay+Delta L=2 ODE at m_tilde_1 = 0.015 eV.",
    )

    # AUD-05: Dutta (arXiv:2609.20033v1) Fig. 2 minimum M_1^min regime validity vs 10^12 GeV tau-Yukawa threshold!
    min_1no = min(t3["M1_min_2rhn_1fl_NO"], key=lambda r: r["M1_min_GeV"])
    add_check(
        "AUD-05",
        "arXiv:2609.20033v1 (Dutta 2026)",
        "Fig. 2 & Eq. (26), pp. 14-15 PNG inspected",
        stated_value=1.0e12,
        computed_value=min_1no["M1_min_GeV"],
        tol_rel=0.05,
        unit="GeV (threshold 10^12 GeV)",
        note="Unflavored Eq. (8)/(26) requires T ~ M_1 > 10^12 GeV; the minimum of the 2-RHN NO curve drops well below 10^12 GeV into the two-flavor (tau vs e+mu) regime.",
    )

    # AUD-06: Dutta (arXiv:2609.20033v1) IO claim 'M_1^min >= 10^14 GeV' vs exact 2-flavor IO M_1^min
    min_2io = min(t3["M1_min_2rhn_2fl_IO"], key=lambda r: r["M1_min_GeV"])
    add_check(
        "AUD-06",
        "arXiv:2609.20033v1 (Dutta 2026)",
        "Sec. V, p. 14 PNG inspected",
        stated_value=1.0e14,
        computed_value=min_2io["M1_min_GeV"],
        tol_rel=0.10,
        unit="GeV",
        note="Dutta's unflavored estimate finds M_1^min >= 10^14 GeV for 2-RHN IO; exact two-flavor NuFIT 7.0 Boltzmann kinetics reopen viable 2-RHN IO leptogenesis orders of magnitude below 10^14 GeV.",
    )

    # AUD-07: Dutta (arXiv:2609.20033v1) Eq. (8) conversion factor 0.96e-2 vs exact (3/4)*(28/79)/(2387/86)
    add_check(
        "AUD-07",
        "arXiv:2609.20033v1 (Dutta 2026)",
        "Eq. (8), p. 6",
        stated_value=t5["bdp_f_identity"]["dutta_eq8_stated"],
        computed_value=t5["bdp_f_identity"]["dutta_eq8_exact_coeff"]["mid"],
        tol_rel=0.01,
        unit="dimensionless",
        note="Exact (3/4)*(28/79)/(2387/86) = 0.00957369, matching 0.96e-2 to 0.27% (f = 2387/86 = 108.5/(43/11) includes N_1 dof).",
    )

    # AUD-08: PRD 114 (arXiv:2504.07819, settled[0]) Eq. (17) eta_B/N_{B-L} = 0.013 vs S+2RHN+broken-phase
    add_check(
        "AUD-08",
        "arXiv:2504.07819 (Liu & Wu, PRD 114, 2026; settled[0])",
        "Eq. (17), p. 4",
        stated_value=t5["bdp_f_identity"]["prd114_eq17_stated"],
        computed_value=t5["bdp_f_identity"]["prd114_eq17_S_2rhn_brk_exact"]["mid"],
        tol_rel=0.05,
        unit="dimensionless eta_B/N_{B-L}",
        note="SM symmetric-phase 0.01298 matches 0.013 to 0.14%, but adding the singlet S + 2 RHNs (g_*S=111.25) and broken-phase sphaleron decoupling c_sph=12/37 shifts the coefficient down by >11%.",
    )

    # AUD-09: Review #1900 (Zhang & Cui, Dec 2026) M2/M1=2 loop ratio r & missing-midpoint radial gap
    r19 = t2["review_1900_missing_midpoint_repro"]
    add_check(
        "AUD-09",
        "OpenRSI #1900 (Zhang & Cui 2026)",
        "Certified example (M2/M1=2)",
        stated_value=0.37115301669,
        computed_value=r19["r"]["mid"],
        tol_rel=1e-9,
        unit="dimensionless r = h_DNN/g_DNN",
        note="Independent 80-dps Arb check reproduces #1900's r(x=4) and radial missing-midpoint gap > 0.09603.",
    )

    # AUD-10: Abada et al. (hep-ph/0605281) Eq. (23) b*sqrt(p_e) vs fixed-PMNS NuFIT 7.0 max |eps_e|
    row_no_e = next(
        r for r in t2["fixed_pmns_atlas"]
        if r["fit"] == "ATM_IC23" and r["ordering"] == "NO" and r["t_eV"] == 0.05 and r["M2_over_M1"] == "inf" and r["direction"] == "e"
    )
    add_check(
        "AUD-10",
        "arXiv:hep-ph/0605281 (Abada et al. 2006)",
        "Eq. (23) vs fixed-PMNS NuFIT 7.0 (NO, e)",
        stated_value=row_no_e["abada_bound_at_same_p_eV"],
        computed_value=row_no_e["max_val_eV"],
        tol_rel=0.10,
        unit="eV (|eps_e|/C_DI)",
        note="Because |U_e3|^2 = 0.02240 in NuFIT 7.0, fixed-PMNS 2-RHN NO suppresses |eps_e| far below the PMNS-independent Abada ceiling b*sqrt(p_e).",
    )

    # AUD-11: NNRR (hep-ph/0601084) Eq. (31) 2-flavor C^l_{22} = 196/460 (vs Abada 0605281 Eq. 56 417/589 / 2)
    add_check(
        "AUD-11",
        "arXiv:hep-ph/0601084 (NNRR 2006)",
        "Eq. (31), 2-flavor C^l_{aa} (t,b,tau in eq)",
        stated_value=196.0 / 460.0,
        computed_value=t3["spectator_matrices"]["T_1e9_to_1e12"]["C_l_float"][0][0],
        tol_rel=1e-12,
        unit="dimensionless rational",
        note="Exact SymPy chemical-equilibrium derivation reproduces NNRR Eqs. (31)-(33) identically and confirms Onsager reciprocity C_eff == C_eff^T > 0.",
    )
    add_check(
        "AUD-11b",
        "arXiv:hep-ph/0605281 (Abada et al. 2006)",
        "Eq. (56), 2-flavor -A_{22} = 417/589 vs 2*C^l_NNRR(31)",
        stated_value=417.0 / 589.0,
        computed_value=2.0 * t3["spectator_matrices"]["T_1e9_to_1e12"]["C_l_float"][0][0],
        tol_rel=0.05,
        unit="dimensionless doublet convention",
        note="Abada Eq. (56) uses a different 2-flavor Yukawa/spectator closure (417/589 = 0.7080 vs NNRR Eq. (31) 196/230 = 0.8522, -16.9%); Eq. (54) 151/179 matches NNRR Eq. (32) identically.",
    )

    # AUD-12: Planck 2018 vs ACT DR6 (arXiv:2503.14452) baryon-to-photon ratio shift
    add_check(
        "AUD-12",
        "arXiv:2503.14452 (ACT DR6) vs arXiv:1807.06209 (Planck 2018)",
        "Abstract Omega_b h^2 (0.0226 vs 0.0224)",
        stated_value=t5["cosmological_bau"]["planck2018_eta_B"]["mid"],
        computed_value=t5["cosmological_bau"]["act_dr6_eta_B"]["mid"],
        tol_rel=0.005,
        unit="eta_B",
        note="ACT DR6+Planck+DESI Omega_b h^2 = 0.0226 +/- 0.0001 shifts eta_B upward by +0.89% relative to Planck 2018 (0.0224 +/- 0.0001), tightening M_1^min by ~0.9%.",
    )

    manual_entries = [
        {"id": "MAN-01", "category": "manual_reading_only", "source": "arXiv:2211.11084", "note": "Card source 1: Snowmass 2021 Energy Frontier Report (abstract & metadata verified, HTTP 200)."},
        {"id": "MAN-02", "category": "manual_reading_only", "source": "inspirehep 41dd6153 / doi:10.1016/j.ppnp.2026.104244", "note": "Card source 2: van de Vis, de Vries, Postma, PPNP 150 (2026) 104244, 'Bubble trouble: A review on electroweak baryogenesis' (pp. 1-3, 55-59 read; confirms VIA leading-order cancellation and open EWBG problems)."},
        {"id": "MAN-03", "category": "manual_reading_only", "source": "arXiv:2612.27390v1", "note": "NuFIT 7.0 (16 Dec 2026): Table 2 PNG visually inspected for ATM-IC23 (Delta chi^2_IO = 5.0) and ATM-tables (Delta chi^2_IO = 14.2) best fits and 3-sigma ranges."},
        {"id": "MAN-04", "category": "manual_reading_only", "source": "arXiv:2609.24990v1", "note": "Spalding (21 Sep 2026): singlet-scalar assisted three-flavored hierarchical leptogenesis (abstract & TOC read)."},
        {"id": "MAN-05", "category": "manual_reading_only", "source": "arXiv:2612.18980v1", "note": "Alonso, Dimakou, Khoze (11 Dec 2026): 'No baryogenesis from Callan-Rubakov processes in the Standard Model' (pp. 1-3 read; Sakharov-III no-go exemplar)."},
        {"id": "MAN-06", "category": "manual_reading_only", "source": "arXiv:2612.36841v2", "note": "Zhang & Zhao (22 Dec 2026): residual CP symmetry low-scale leptogenesis (pp. 1-3 read)."},
        {"id": "MAN-07", "category": "manual_reading_only", "source": "arXiv:2612.44762v1", "note": "Xu & Zhao (28 Dec 2026): highly decoupled RHN for flavored and wash-in leptogenesis (pp. 1-3 read)."},
        {"id": "MAN-08", "category": "manual_reading_only", "source": "OpenRSI #1892 (Bo Chen, 16 Dec 2026)", "note": "Accepted Grade-B PC-112 submission: sharp free-U joint flavored CP support function and fixed-angle ellipsoid."},
        {"id": "MAN-09", "category": "manual_reading_only", "source": "arXiv:0802.2962", "note": "Davidson, Nardi, Nir (Phys. Rept. 466, 2008): Eqs. (5.10), (5.13)-(5.14) verified from PDF text."},
        {"id": "MAN-10", "category": "manual_reading_only", "source": "arXiv:hep-ph/0103065", "note": "Casas & Ibarra (2001): complex orthogonal R parameterization (HTTP 200)."},
        {"id": "MAN-11", "category": "manual_reading_only", "source": "arXiv:hep-ph/0202239", "note": "Davidson & Ibarra (2002): classic global bound |eps_1| <= 3 M_1 (m_3-m_1)/(16 pi v^2) (HTTP 200)."},
        {"id": "MAN-12", "category": "manual_reading_only", "source": "arXiv:hep-ph/0309342", "note": "Pilaftsis & Underwood (2004): width-regulated resonant self-energy formalism (HTTP 200)."},
        {"id": "MAN-13", "category": "manual_reading_only", "source": "arXiv:hep-ph/0312203", "note": "Hambye et al. (2004): cited as Ref. [32] in BDP 2004 pointing out x_3 != 0 correction (verified from 0401240 bib PDF)."},
        {"id": "MAN-14", "category": "manual_reading_only", "source": "arXiv:hep-ph/9605319", "note": "Covi, Roulet, Vissani (1996): one-loop CP decay asymmetry convention (HTTP 200)."},
        {"id": "MAN-15", "category": "manual_reading_only", "source": "doi:10.1016/0370-2693(86)91126-3", "note": "Fukugita & Yanagida (1986), Phys. Lett. B 174, 45-47 (Crossref verified)."},
        {"id": "MAN-16", "category": "manual_reading_only", "source": "doi:10.1103/PhysRevD.42.3344", "note": "Harvey & Turner (1990), Phys. Rev. D 42, 3344-3349 (Crossref verified)."},
        {"id": "MAN-17", "category": "manual_reading_only", "source": "doi:10.1103/69vn-4p32", "note": "Liu & Wu (2026), Phys. Rev. D 114 (Crossref & SCOAP3 111181 verified; same paper as arXiv:2504.07819)."},
        {"id": "MAN-18", "category": "manual_reading_only", "source": "arXiv:hep-ph/0601084", "note": "Nardi, Nir, Roulet, Racker (2006): Eq. (33) verified directly from PDF text."},
    ]

    n_flagged = sum(1 for c in checks if c["flagged"])
    out = {
        "problem": "PC-112",
        "schema": "pc-audit/1",
        "checked_by_calculation_count": len(checks),
        "flagged_count": n_flagged,
        "manual_reading_only_count": len(manual_entries),
        "checked_by_calculation": checks,
        "manual_reading_only": manual_entries,
    }
    path = DATA_DIR / "audit_report.json"
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"AUDIT DONE -> {path}: {len(checks)} calculated ({n_flagged} flagged), {len(manual_entries)} manual.")
    for c in checks:
        flag_s = "FLAG" if c["flagged"] else "OK  "
        print(f"  [{flag_s}] {c['id']} ({c['source']}): stated={c['stated_value']:.5g}, comp={c['computed_value']:.5g}, diff={c['rel_diff_pct']:.2f}%")


if __name__ == "__main__":
    main()
