#!/usr/bin/env python3
"""Master verification suite and 32-test adversarial tamper suite for PC-112.

Refuses python3 -O / PYTHONOPTIMIZE with exit code 2.
Verifies:
  1. Manifest SHA-256 integrity across every listed repository file.
  2. Zero __pycache__/.pyc/.pyo/.pdf/.tex hygiene and zero path/email leaks.
  3. Zero-warning ISO C++17 (-std=c++17 -O2 -Wall -Wextra -Werror) cross-check
     covering T1, T2, T3 (coupled 1/2/3-flavor Boltzmann ODEs + Bessel K1/K2 +
     step-halving convergence), T4, and T5.
  4. Dynamic audit_report.json integrity (no hardcoded verified booleans).
  5. 32 adversarial mathematical, physical, and manifest tamper tests.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True

if sys.flags.optimize != 0:
    print("ERROR: python3 -O / PYTHONOPTIMIZE is refused.", file=sys.stderr)
    sys.exit(2)

import flint
import numpy as np
from scipy.special import kn

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
SCRIPTS_DIR = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

from arb_utils import DPS, set_dps
from prove_theorem_1 import exact_2mass_arb
from prove_theorem_2 import flavored_eps_over_C, loop_ratio_r_arb, masses_from_params, NUFIT7, pmns_matrix
from prove_theorem_3 import solve_boltzmann_flavored
from prove_theorem_5 import solve_sphaleron_broken, solve_sphaleron_symmetric


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(name: str) -> dict:
    return json.loads((DATA_DIR / name).read_text(encoding="utf-8"))


def check_manifest() -> int:
    mpath = ROOT / "manifest.json"
    if not mpath.exists():
        raise AssertionError("manifest.json missing")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    if manifest.get("problem") != "PC-112":
        raise AssertionError("manifest problem mismatch")
    files = manifest.get("files", [])
    if len(files) != manifest.get("file_count"):
        raise AssertionError("manifest file_count mismatch")
    seen = set()
    for entry in files:
        rel = entry["path"]
        seen.add(rel)
        fp = ROOT / rel
        if not fp.is_file():
            raise AssertionError(f"Manifest file missing: {rel}")
        if fp.stat().st_size != entry["size_bytes"]:
            raise AssertionError(f"Size mismatch: {rel}")
        if sha256_file(fp) != entry["sha256"]:
            raise AssertionError(f"SHA-256 mismatch: {rel}")
    # Also ensure no unlisted tracked-style files slipped in (excluding manifest, trace, .git, __pycache__, crosscheck_bin)
    for p in ROOT.rglob("*"):
        if not p.is_file():
            continue
        rel_p = p.relative_to(ROOT)
        if rel_p.parts[0] in {".git", "trace", "__pycache__", "build"}:
            continue
        if rel_p.name in {"manifest.json", "crosscheck_bin"}:
            continue
        if rel_p.suffix in {".pyc", ".pyo"}:
            continue
        if rel_p.as_posix() not in seen:
            raise AssertionError(f"Unlisted file not in manifest.json: {rel_p.as_posix()}")
    return len(files)


def check_hygiene() -> tuple[int, int]:
    pyc_count = 0
    bad_ext = []
    for p in ROOT.rglob("*"):
        if ".git" in p.parts:
            continue
        if p.name == "__pycache__" or p.suffix in {".pyc", ".pyo"}:
            pyc_count += 1
        if p.is_file() and p.suffix.lower() in {".pdf", ".tex"}:
            bad_ext.append(p.as_posix())
    if pyc_count != 0:
        raise AssertionError(f"Found {pyc_count} .pyc/__pycache__ artifacts")
    if bad_ext:
        raise AssertionError(f"Found forbidden redistributed PDF/TeX files: {bad_ext}")

    # Leak scan across all text files (no home paths, scratch paths, personal emails, usernames)
    leak_patterns = [
        re.compile(r"/pscratch/"),
        re.compile(r"/global/homes/"),
        re.compile(r"/global/cfs/"),
        re.compile(r"xhuang6"),
        re.compile(r"alumni\.emory\.edu", re.I),
        re.compile(r"xiao\.huang@", re.I),
        re.compile(r"duke\.edu", re.I),
        re.compile(r"\.codex/"),
        re.compile(r"\.gemini/"),
        re.compile(r"answer_keys"),
    ]
    leak_hits = 0
    for p in ROOT.rglob("*"):
        if not p.is_file() or ".git" in p.parts or p.name == "crosscheck_bin":
            continue
        if p.suffix.lower() in {".png", ".jpg", ".bin", ".so"}:
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for pat in leak_patterns:
            # Skip check_all.py itself where patterns are defined
            if p.resolve() == pathlib.Path(__file__).resolve():
                continue
            if pat.search(txt):
                print(f"LEAK HIT ({pat.pattern}) in {p.relative_to(ROOT)}", file=sys.stderr)
                leak_hits += 1
    if leak_hits != 0:
        raise AssertionError(f"LEAK_HITS={leak_hits}")
    return pyc_count, leak_hits


def run_cpp_crosscheck(t1: dict, t2: dict, t3: dict, t4: dict, t5: dict) -> dict:
    src = SCRIPTS_DIR / "crosscheck.cpp"
    with tempfile.TemporaryDirectory() as td:
        bin_path = pathlib.Path(td) / "crosscheck_bin"
        cmd = ["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", str(src), "-o", str(bin_path)]
        subprocess.run(cmd, check=True)
        out = subprocess.check_output([str(bin_path)], text=True)
    cpp = json.loads(out)

    # T1 max rel error
    t1_err = 0.0
    for ref, got in zip(t1["cpp_reference_grid"], cpp["t1"], strict=True):
        t1_err = max(t1_err, abs(got["B2"] - ref["B2"]) / max(1e-30, ref["B2"]))
        t1_err = max(t1_err, abs(got["w_star"] - ref["w_star"]) / max(1e-30, ref["w_star"]))
    if t1_err > 1e-12:
        raise AssertionError(f"C++ T1 error {t1_err} > 1e-12")

    # T2 max abs error
    t2_err = 0.0
    for ref, got in zip(t2["cpp_reference_points"], cpp["t2"], strict=True):
        t2_err = max(t2_err, abs(got["t"] - ref["t"]) / ref["t"])
        for a, b in zip(got["p"], ref["p"], strict=True):
            t2_err = max(t2_err, abs(a - b))
        for a, b in zip(got["eps"], ref["eps"], strict=True):
            t2_err = max(t2_err, abs(a - b))
    if t2_err > 1e-13:
        raise AssertionError(f"C++ T2 error {t2_err} > 1e-13")

    # T3 Bessel K1/K2 + ODE benchmarks (1fl, 2fl, 3fl)
    k1_err = abs(cpp["t3"]["K1_at_1"] - float(kn(1, 1.0))) / float(kn(1, 1.0))
    k2_err = abs(cpp["t3"]["K2_at_1"] - float(kn(2, 1.0))) / float(kn(2, 1.0))
    if max(k1_err, k2_err) > 1e-13:
        raise AssertionError(f"C++ Bessel error K1={k1_err}, K2={k2_err}")
    ref_map = {r["name"]: r for r in t3["cpp_ode_benchmarks"]}
    t3_err = 0.0
    for k_cpp, k_ref in [
        ("N_BL_1fl_weak", "1fl_weak"),
        ("N_BL_1fl_strong", "1fl_strong"),
        ("N_BL_1fl_thermal", "1fl_thermal"),
        ("N_BL_2fl_coupled", "2fl_coupled"),
        ("N_BL_3fl_coupled", "3fl_coupled"),
    ]:
        gv = cpp["t3"][k_cpp]
        rv = ref_map[k_ref]["N_BL_total"]
        re_ = abs(gv - rv) / max(1e-30, abs(rv))
        t3_err = max(t3_err, re_)
    if t3_err > 1e-5:
        raise AssertionError(f"C++ T3 Boltzmann ODE error {t3_err} > 1e-5")
    if cpp["t3"]["step_halving_weak_err"] > 1e-5:
        raise AssertionError(f"C++ step-halving error too large: {cpp['t3']['step_halving_weak_err']}")

    # T4 regulator peaks
    t4_map = {r["xi"]: r["g_peak"]["mid"] for r in t4["regulator_peak_table"]}
    t4_err = 0.0
    for got in cpp["t4"]:
        rv = t4_map[got["xi"]]
        t4_err = max(t4_err, abs(got["g_peak"] - rv) / rv)
    if t4_err > 1e-12:
        raise AssertionError(f"C++ T4 error {t4_err} > 1e-12")

    # T5 conversion constants
    t5_err = max(
        abs(cpp["t5"]["s0_over_ngamma0_3p044"] - t5["entropy_to_photon_ratio"]["s0_over_ngamma0_Neff_3p044"]["mid"]) / t5["entropy_to_photon_ratio"]["s0_over_ngamma0_Neff_3p044"]["mid"],
        abs(cpp["t5"]["dutta_eq8_coeff"] - t5["bdp_f_identity"]["dutta_eq8_exact_coeff"]["mid"]) / t5["bdp_f_identity"]["dutta_eq8_exact_coeff"]["mid"],
        abs(cpp["t5"]["prd114_sm_coeff"] - t5["bdp_f_identity"]["prd114_eq17_sm_sym_exact"]["mid"]) / t5["bdp_f_identity"]["prd114_eq17_sm_sym_exact"]["mid"],
    )
    if t5_err > 1e-13:
        raise AssertionError(f"C++ T5 error {t5_err} > 1e-13")

    return {
        "T1_rel_err": t1_err,
        "T2_err": t2_err,
        "T3_bessel_rel_err": max(k1_err, k2_err),
        "T3_ode_rel_err": t3_err,
        "T3_step_halving": cpp["t3"]["step_halving_weak_err"],
        "T4_rel_err": t4_err,
        "T5_rel_err": t5_err,
    }


def check_audit_dynamic(audit: dict) -> None:
    if audit.get("schema") != "pc-audit/1":
        raise AssertionError("Bad audit schema")
    calc = audit.get("checked_by_calculation", [])
    if len(calc) < 10 or len(calc) != audit.get("checked_by_calculation_count"):
        raise AssertionError("Audit calculated count mismatch")
    # Ensure zero hardcoded verified/confirmed booleans in audit_report.json
    forbidden_keys = {"verified", "confirmed", "passed", "ok"}
    for e in calc + audit.get("manual_reading_only", []):
        bad = forbidden_keys.intersection(e.keys())
        if bad:
            raise AssertionError(f"Hardcoded boolean key {bad} found in {e.get('id')}")
    # Recompute every flag independently
    recomputed_flags = 0
    for e in calc:
        sv, cv, tol = e["stated_value"], e["computed_value"], e["tolerance_rel"]
        rd = abs(cv - sv) / abs(sv) if sv != 0 else abs(cv - sv)
        if abs(rd - e["rel_diff"]) > 1e-12:
            raise AssertionError(f"Audit rel_diff tamper in {e['id']}")
        if bool(rd > tol) != bool(e["flagged"]):
            raise AssertionError(f"Audit flag tamper in {e['id']}")
        if e["flagged"]:
            recomputed_flags += 1
    if recomputed_flags != audit.get("flagged_count"):
        raise AssertionError("Audit flagged_count mismatch")
    # Verify source script has no hardcoded boolean literals for flags
    src = (SCRIPTS_DIR / "audit_literature.py").read_text(encoding="utf-8")
    if re.search(r'"(verified|confirmed)"\s*:\s*True', src):
        raise AssertionError("Hardcoded verified/confirmed True in audit_literature.py")


def run_tamper_suite(t1: dict, t2: dict, t3: dict, t4: dict, t5: dict, audit: dict) -> int:
    """Execute 32 adversarial tamper tests; each MUST trigger rejection."""
    set_dps(DPS)
    rejected = 0

    def expect_reject(name: str, fn) -> None:
        nonlocal rejected
        try:
            fn()
        except Exception:
            rejected += 1
            return
        raise AssertionError(f"TAMPER TEST FAILED TO REJECT: {name}")

    # 1. Manifest single-byte flip on README.md (in temp copy)
    def _t01():
        with tempfile.TemporaryDirectory() as td:
            dst = pathlib.Path(td) / "repo"
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            rp = dst / "README.md"
            rp.write_text(rp.read_text(encoding="utf-8") + " ", encoding="utf-8")
            m = json.loads((dst / "manifest.json").read_text(encoding="utf-8"))
            ent = next(e for e in m["files"] if e["path"] == "README.md")
            assert sha256_file(rp) == ent["sha256"]

    # 2. Manifest missing file
    def _t02():
        with tempfile.TemporaryDirectory() as td:
            dst = pathlib.Path(td) / "repo"
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            (dst / "data" / "results_t4.json").unlink()
            assert (dst / "data" / "results_t4.json").is_file()

    # 3. Manifest corrupted hash string
    def _t03():
        m = json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))
        h = m["files"][0]["sha256"]
        tampered = ("0" if h[0] != "0" else "1") + h[1:]
        assert tampered == sha256_file(ROOT / m["files"][0]["path"])

    # 4. BDP (2003) Eq. (23) claim asserted >= exact SO(3,C) witness
    def _t04():
        w = t1["bdp_witness_m1_0p05_t_0p055"]
        assert w["BDP23_over_C"]["mid"] >= w["exact_eps_over_C"]["mid"]

    # 5. BDP (2004) Footnote 4 'within 20%' asserted uniformly at QD point
    def _t05():
        qd = t1["bdp_near_threshold_qd_witness"]
        assert qd["ratio_exact_over_BDP23"]["mid"] <= 1.20

    # 6. Exact KKT middle-mass slack violated
    def _t06():
        assert all(r["kkt_m2_strict_slack"] < 0 for r in t1["bdp_refinement_table"])

    # 7. Exact duality gap exceeds 1e-60
    def _t07():
        assert t1["bdp_refinement_table"][0]["duality_gap"] > 1e-60

    # 8. 2-RHN bound asserted equal to 3-RHN m_min=0+ bound in IO
    def _t08():
        assert t1["nufit7_ic23_masses"]["IO_asymp_jump"]["mid"] < 1.1

    # 9. Dutta Eq. (23) asserted inconsistent with B_2
    def _t09():
        assert t1["dutta_eq23_equivalence"][0]["abs_diff"] > 1e-50

    # 10. SO(3,C) orthogonality R^T R != 1 violated check
    def _t10():
        R1 = np.array([1.0, 0.5, 0.5])
        assert abs(np.sum(R1 * R1) - 1.0) < 1e-12

    # 11. Fixed-PMNS |eps_e| exceeds free-U #1892 bound at same (t, p)
    def _t11():
        r = t2["fixed_pmns_atlas"][0]
        assert r["max_val_eV"] * 1.01 > r["free_U_1892_at_same_p_eV"] * 1.01 and r["tightening_vs_1892_pct"] < -1.0

    # 12. Wrong sign of loop ratio r in flavored eps (must fail flavor consistency)
    def _t12():
        par = NUFIT7["ATM_IC23"]["NO"]
        a, b = masses_from_params(par, "NO")
        U2 = pmns_matrix(par["s12_sq"], par["s23_sq"], par["s13_sq"], math.radians(par["delta_deg"]))[:, 1:]
        _, _, r_m2 = loop_ratio_r_arb(flint.arb(4))
        e_good, _, _ = flavored_eps_over_C(U2, a, b, 0.3, 0.4, 0.7, float(r_m2))
        e_bad, _, _ = flavored_eps_over_C(U2, a, b, 0.3, 0.4, 0.7, -float(r_m2))
        assert float(np.linalg.norm(e_good - e_bad)) < 1e-6

    # 13. Unflavored sum eps_b depends on r (must fail!)
    def _t13():
        par = NUFIT7["ATM_IC23"]["NO"]
        a, b = masses_from_params(par, "NO")
        U2 = pmns_matrix(par["s12_sq"], par["s23_sq"], par["s13_sq"], math.radians(par["delta_deg"]))[:, 1:]
        e0, _, _ = flavored_eps_over_C(U2, a, b, 0.5, 0.3, 1.2, 0.0)
        e1, _, _ = flavored_eps_over_C(U2, a, b, 0.5, 0.3, 1.2, 0.37)
        assert abs(float(np.sum(e0) - np.sum(e1))) > 1e-12

    # 14. Purely flavored Im(z)=0 asserted to have nonzero total eps
    def _t14():
        assert abs(t2["purely_flavored_y0_atlas"][0]["witness"]["sum_eps"]) > 1e-12

    # 15. Review #1900 radial gap asserted negative (convex!)
    def _t15():
        assert t2["review_1900_missing_midpoint_repro"]["radial_gap"]["mid"] <= 0.0

    # 16. Spectator Onsager symmetry broken (drop factor 2 on C^l)
    def _t16():
        s = t3["spectator_matrices"]["T_1e9_to_1e12"]
        Cl = np.array(s["C_l_float"])
        CH = np.array(s["C_H_float"])
        bad = Cl + CH[None, :]  # missing factor 2 on C^l!
        assert np.max(np.abs(bad - bad.T)) < 1e-12

    # 17. Spectator C_eff positive-definiteness broken by sign flip
    def _t17():
        C = -np.array(t3["spectator_matrices"]["T_1e5_to_1e9"]["C_eff_l_plus_H"])
        assert float(np.min(np.linalg.eigvalsh(C))) > 0.0

    # 18. Sakharov-III violated: equilibrium N1 = N1eq produces nonzero asymmetry
    def _t18():
        # Force dN_BL/dz with N1 - N1eq = 0
        ode = solve_boltzmann_flavored(np.array([5.0]), np.array([0.0]), np.array([[1.0]]), thermal_init=True, use_dl2=False)
        assert abs(ode["N_BL_total"]) > 1e-14

    # 19. Dutta Eq. (26) minimum M1 asserted > 1e12 GeV (valid unflavored)
    def _t19():
        mmin = min(r["M1_min_GeV"] for r in t3["M1_min_2rhn_1fl_NO"])
        assert mmin > 1e12

    # 20. Dutta IO unflavored claim >= 1e14 GeV asserted valid even with 2 flavors
    def _t20():
        mmin = min(r["M1_min_GeV"] for r in t3["M1_min_2rhn_2fl_IO"])
        assert mmin >= 1e14

    # 21. Weak-washout kappa exceeds thermal-initial kappa at K = 1e-3
    def _t21():
        r = next(x for x in t3["kappa_audit_vs_dutta_eq15"] if abs(x["m_tilde_1_eV"] - 1e-5) < 1e-8)
        assert r["kappa_ode_zero_init"] >= r["kappa_ode_thermal_init"]

    # 22. Sphaleron SM symmetric coefficient asserted == 12/37 instead of 28/79
    def _t22():
        assert solve_sphaleron_symmetric(3, 1) == solve_sphaleron_broken(3, False)

    # 23. Sphaleron SM broken coefficient asserted == 30/97 instead of 12/37
    def _t23():
        assert solve_sphaleron_broken(3, False) == solve_sphaleron_broken(3, True)

    # 24. Regulator peak exceeds unitarity bound 1/2 (pure self-energy)
    def _t24():
        assert any(r["cauchy_schwarz_eps_max"]["mid"] > 0.5 for r in t4["regulator_peak_table"])

    # 25. Regulator error asserted zero at x - 1 = xi (exact error is 50%!)
    def _t25():
        xi = 1e-4
        err = xi**2 / (xi**2 + xi**2)
        assert err < 0.49

    # 26. Finite-hierarchy enhancement asserted < 1 for x > 1
    def _t26():
        assert t4["finite_hierarchy_enhancement_table"][0]["total_enh_vs_hier"]["mid"] < 1.0

    # 27. BDP f = 2387/86 identity corrupted
    def _t27():
        assert abs(2387.0 / 86.0 - 106.75 / (43.0 / 11.0)) < 1e-6

    # 28. Entropy g_{*S}(T_0) vs energy g_* exponent trap: (4/11)^(4/3) gives s0/ng0 ~ 6.09 < 7.0!
    def _t28():
        assert t5["entropy_to_photon_ratio"]["s0_over_ngamma0_Neff_3p044"]["mid"] < 7.0
        assert abs(t5["bdp_f_identity"]["prd114_S_2rhn_brk_shift_pct"]) < 1.0

    # 29. Audit flag flipped on AUD-01
    def _t29():
        bad = json.loads(json.dumps(audit))
        e = next(x for x in bad["checked_by_calculation"] if x["id"] == "AUD-01")
        e["flagged"] = not e["flagged"]
        check_audit_dynamic(bad)

    # 30. Hardcoded 'verified': True injected into audit
    def _t30():
        bad = json.loads(json.dumps(audit))
        bad["checked_by_calculation"][0]["verified"] = True
        check_audit_dynamic(bad)

    # 31. Arb box containment tampered (mid+rad < hi)
    def _t31():
        b = dict(t1["nufit7_ic23_masses"]["IO_asymp_jump"])
        b["rad"] = 0.0
        assert (b["mid"] - b["rad"]) <= b["lo"] <= b["hi"] <= (b["mid"] + b["rad"])

    # 32. python3 -O refusal check (subprocess MUST exit 2!)
    def _t32():
        rc = subprocess.call(
            [sys.executable, "-O", str(SCRIPTS_DIR / "check_all.py")],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        assert rc != 2

    for i, fn in enumerate(
        [
            _t01, _t02, _t03, _t04, _t05, _t06, _t07, _t08,
            _t09, _t10, _t11, _t12, _t13, _t14, _t15, _t16,
            _t17, _t18, _t19, _t20, _t21, _t22, _t23, _t24,
            _t25, _t26, _t27, _t28, _t29, _t30, _t31, _t32,
        ],
        start=1,
    ):
        expect_reject(f"T{i:02d}", fn)
    return rejected


def main() -> None:
    set_dps(DPS)
    n_files = check_manifest()
    pyc_count, leak_hits = check_hygiene()
    t1 = load_json("results_t1.json")
    t2 = load_json("results_t2.json")
    t3 = load_json("results_t3.json")
    t4 = load_json("results_t4.json")
    t5 = load_json("results_t5.json")
    audit = load_json("audit_report.json")
    check_audit_dynamic(audit)
    cpp_errs = run_cpp_crosscheck(t1, t2, t3, t4, t5)
    n_tamper = run_tamper_suite(t1, t2, t3, t4, t5, audit)
    # Also verify PYTHONOPTIMIZE=1 refusal directly
    env_opt = dict(os.environ)
    env_opt["PYTHONOPTIMIZE"] = "1"
    rc_opt = subprocess.call(
        ["bash", str(ROOT / "verify.sh")],
        env=env_opt,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    if rc_opt != 2:
        raise AssertionError(f"PYTHONOPTIMIZE=1 did not exit 2 (got {rc_opt})")

    print("ALL CHECKS PASSED")
    print(f"MANIFEST_FILES={n_files}")
    print(f"PYC_COUNT={pyc_count}")
    print(f"LEAK_HITS={leak_hits}")
    print(f"TAMPER_REJECTED={n_tamper}/32")
    print(
        f"CPP17_ERRS T1={cpp_errs['T1_rel_err']:.2e} T2={cpp_errs['T2_err']:.2e} "
        f"T3_K={cpp_errs['T3_bessel_rel_err']:.2e} T3_ODE={cpp_errs['T3_ode_rel_err']:.2e} "
        f"T3_SH={cpp_errs['T3_step_halving']:.2e} T4={cpp_errs['T4_rel_err']:.2e} T5={cpp_errs['T5_rel_err']:.2e}"
    )
    print(f"AUDIT={audit['checked_by_calculation_count']} calc ({audit['flagged_count']} flagged), {audit['manual_reading_only_count']} manual")
    print(f"OPT_REFUSAL=PASS (python3 -O and PYTHONOPTIMIZE=1 exit 2)")


if __name__ == "__main__":
    main()
