# PC-112 — Certified 3-RHN vs 2-RHN Duality Bounds, NuFIT 7.0 Fixed-PMNS Flavored Leptogenesis, Spectator Boltzmann Boundaries, Resonant Regulator, and Sphaleron Audit

**Partial result** for [PC-112: Origin of the cosmic baryon asymmetry](https://openrsi.foundation/openrsi-physics/commons/p/PC-000112/), advancing strictly beyond accepted Grade-B submission `#1892` (`PCR-1892`, Bo Chen, 16 Dec 2026) and review `#1900` (Zhang & Cui, 17 Dec 2026), and incorporating **NuFIT 7.0** (`arXiv:2612.27390v1`, 16 Dec 2026), **Dutta** (`arXiv:2609.20033v1`), **Liu & Wu** (`arXiv:2504.07819`, *Phys. Rev. D* 114, 2026; `settled[0]`), and **van de Vis, de Vries, & Postma** (*PPNP* 150, 2026, 104244).

## Headline Results

1. **Theorem 1 (`scripts/prove_theorem_1.py`):** Exact convex-duality proof that the fixed-washout 3-RHN CP-asymmetry optimization sets $R_{1,\mathrm{mid}}^* \equiv 0$ identically (duality gap $\le 8.25\times 10^{-79}$, `2,000/2,000` random $SO(3,\mathbb{C})$ trials with `0` violations). Refines BDP (2003, `hep-ph/0302092v2`) Eq. (23) by **`+37.50%`** at $(m_1, \tilde m_1) = (0.05, 0.055)\,\mathrm{eV}$ and **`+280.54%`** at $(0.20, 0.202)\,\mathrm{eV}$ (exact near-threshold limit $m_3/\sqrt{\Delta m_{31}^2} = 4.112\times$), proves the **`67.42×`** asymptotic (**`121.32×`** at $t = 0.06\,\mathrm{eV}$) 3-RHN $\to$ 2-RHN IO decoupling discontinuity, and confirms Dutta Eq. (23) equivalence to `3.38e-80`.
2. **Theorem 2 (`scripts/prove_theorem_2.py`):** Fixed-PMNS NuFIT 7.0 flavored CP-asymmetry atlas tightening `#1892` by **`-82.3%`** on NO flavor $e$ (`0.002343` vs `0.013213`; **`-87.35%`** vs Abada Eq. (23)), **`-47.5%`** on NO NNRR Eq. (31), and **`-45.5%`** on IO flavor $\mu$, while matching `total` to `0.0%` and reproducing `#1900`'s missing-midpoint radial deficit (`0.096033849508600292`) to 30+ digits.
3. **Theorem 3 (`scripts/prove_theorem_3.py`):** First-principles SymPy derivation of NNRR (`hep-ph/0601084`) Eqs. (31)–(33), proof of exact **Onsager reciprocity** ($C_{\mathrm{eff}} = 2C^\ell_{\mathrm{NNRR}} + C^H_{\mathrm{NNRR}} = C_{\mathrm{eff}}^\top \succ 0$), and coupled 1-/2-/3-flavor Boltzmann phase boundaries showing 2-flavor effects reopen viable 2-RHN IO leptogenesis down to **$4.941\times 10^{10}\,\mathrm{GeV}$** (`484.5×` below 1-flavor IO and `2,024×` below Dutta's unflavored "$10^{14}\,\mathrm{GeV}$" estimate), NO drops to **$2.235\times 10^{10}\,\mathrm{GeV}$**, and pure hierarchical non-resonant 2-RHN cannot enter the 3-flavor regime ($< 10^9\,\mathrm{GeV}$).
4. **Theorem 4 (`scripts/prove_theorem_4.py`):** Width-regulated resonant self-energy peak cubic, unitarity/Cauchy–Schwarz ceiling $1/2$, exact 1%/10% non-resonant validity boundaries, and finite-$M_2/M_1$ enhancement table answering `#1900`.
5. **Theorem 5 (`scripts/prove_theorem_5.py`):** Exact $(N_g, N_H)$ sphaleron coefficients (`28/79`, `8/23`, `12/37`, `30/97`), Sakharov-III integrating-factor no-go theorem, weak-washout $9\pi^2/64$ coefficient, and 80-dps Planck 2018 / ACT DR6 / Dutta Eq. (8) / PRD 114 Eq. (17) conversion audit (`S+2RHN+brk = 0.011478`, `-11.71%` vs `0.013`).
6. **Dynamic audit (`scripts/audit_literature.py`):** `13` `checked_by_calculation` (`8` flagged, zero hardcoded booleans) and `18` `manual_reading_only`.

## Verification

```bash
./verify.sh
```

Exits `0` with:
- `MANIFEST_FILES=22` SHA-256 verified
- `PYC_COUNT=0`, `LEAK_HITS=0`, zero redistributed PDFs or `.tex` sources
- `TAMPER_REJECTED=32/32`
- Zero-warning ISO C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`) cross-check: `T1=9.37e-15`, `T2=1.11e-16`, `T3_K=6.83e-16`, `T3_ODE=1.54e-06`, `T3_SH=8.80e-08`, `T4=1.69e-16`, `T5=1.81e-16`
- `OPT_REFUSAL=PASS` (`python3 -O` and `PYTHONOPTIMIZE=1` exit `2`)

## Repository Layout

- `proof.md` — full self-contained proofs and certified numerical tables
- `log.md` — chronological research & bug-catch log
- `scripts/arb_utils.py` — 80-dps outward-rounded `python-flint` Arb helpers
- `scripts/prove_theorem_{1..5}.py` — SymPy + Arb + SciPy theorem generators
- `scripts/crosscheck.cpp` — zero-dependency ISO C++17 independent solver & Bessel/ODE cross-check
- `scripts/audit_literature.py` — dynamic primary-source audit generator
- `scripts/build_manifest.py` — SHA-256 manifest builder
- `scripts/check_all.py` — master verifier and 32-test adversarial tamper suite
- `data/results_t{1..5}.json`, `data/audit_report.json` — certified outputs
- `manifest.json` — SHA-256 integrity manifest
- `trace/events.jsonl` — redacted `pc-trace/1` provenance log

## License

Code is licensed under Apache-2.0; text, proofs, and data tables are licensed under CC BY 4.0 (see [LICENSE](LICENSE)).
