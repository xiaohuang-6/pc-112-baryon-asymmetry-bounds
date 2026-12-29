# Certified 3-RHN vs 2-RHN Duality Bounds, NuFIT 7.0 Fixed-PMNS Flavored Leptogenesis, Onsager-Symmetric Spectator Boltzmann Phase Boundaries, Resonant Regulator, and Sphaleron Audit (`PC-112`)

## Scope and Relation to Prior Work

`PC-112` (*Origin of the cosmic baryon asymmetry*) asks what process generated the observed excess of baryons over antibaryons ($\eta_B \approx 6.14\times 10^{-10}$, $Y_B \approx 8.65\times 10^{-11}$) before primordial nucleosynthesis. This problem remains strictly **open**: identifying the realized mechanism requires new experimental measurements (neutrinoless double-beta decay, leptonic CP violation, EDMs, colliders, and/or primordial gravitational waves).

This submission delivers a **partial result** that advances strictly beyond the accepted Grade-B community result `#1892` (`PCR-1892`, Bo Chen, 16 Dec 2026) and its community review `#1900` (Xinglang Zhang & Zhiqing Cui, 17 Dec 2026), and beyond recent 2025–2026 primary literature:

- **Theorem 1** generalizes fixed-washout CP-asymmetry optimization to **3-RHN Type-I seesaw** ($0 < m_1 < m_2 < m_3$), proves via KKT convex duality that $R_{1,\mathrm{mid}}^* \equiv 0$ identically, refines Buchmüller–Di Bari–Plümacher (2003, `hep-ph/0302092v2`) Eq. (23) and BDP (2004, `hep-ph/0401240`) Eq. (144) / Footnote 4 (quantifying the exact near-threshold divergence $m_{\max}/\sqrt{m_{\max}^2 - m_{\min}^2}$), proves the exact **3-RHN $\to$ 2-RHN decoupling discontinuity** (`67.42×` asymptotic and `121.32×` at $\tilde m_1 = 0.06\,\mathrm{eV}$ in IO), constructs the continuous $|R_{13}|^2 \le \rho_{\max}$ decoupling bridge, and proves 80-dps algebraic equivalence with Dutta (`arXiv:2609.20033v1`, Sep 2026) Eq. (23).
- **Theorem 2** narrows `#1892` (free mixing isometry $U \in \mathbb{C}^{3\times 2}$) to the **physical fixed-PMNS 2-RHN seesaw** using **NuFIT 7.0** (`arXiv:2612.27390v1`, 16 Dec 2026, Table 2 visually inspected PNGs, both `ATM-IC23` and `ATM-tables` plus $\delta_{\mathrm{CP}}$ $3\sigma$ envelopes), proving up to **`-82.3%`** tightening vs `#1892` (`-87.3%` vs Abada et al. `hep-ph/0605281` Eq. (23)), quantifying the purely-flavored ($\mathrm{Im}\,z = 0$) locus, and reproducing `#1900`'s non-convex missing-midpoint witness to 30+ decimal digits in 80-dps Arb.
- **Theorem 3** derives the exact SM chemical-equilibrium spectator matrices $(C^\ell, C^H)$ of Nardi–Nir–Roulet–Racker (`hep-ph/0601084` Eqs. (31)–(33)) from first principles in SymPy, proves exact **Onsager reciprocity** ($C_{\mathrm{eff}} = 2C^\ell_{\mathrm{NNRR}} + C^H_{\mathrm{NNRR}} = C_{\mathrm{eff}}^\top \succ 0$) in every temperature regime, and solves the coupled 1-/2-/3-flavor Boltzmann equations (verified independently by a zero-dependency ISO C++17 Crank–Nicolson solver to `1.54e-6`), showing that 2-flavor effects reopen viable 2-RHN IO leptogenesis down to **$4.94\times 10^{10}\,\mathrm{GeV}$** (`484.5×` below 1-flavor IO and `>2,000×` below Dutta's unflavored "$M_1^{\min} \ge 10^{14}\,\mathrm{GeV}$" estimate), while 2-RHN NO drops to **$2.24\times 10^{10}\,\mathrm{GeV}$** and pure hierarchical non-resonant 2-RHN **cannot** enter the 3-flavor regime ($M_1 < 10^9\,\mathrm{GeV}$).
- **Theorem 4** derives the exact width-regulated self-energy peak cubic, unitarity/Cauchy–Schwarz ceiling ($1/2$ for pure self-energy), 1% and 10% non-resonant validity boundaries in $(M_1, \delta M/M_1, \tilde m_2)$, and finite-$M_2/M_1$ enhancement table directly answering review `#1900`'s caveat.
- **Theorem 5** derives the exact $(N_g, N_H)$ sphaleron chemical-equilibrium coefficients (`28/79`, `8/23`, `12/37`, `30/97`), proves the exact Sakharov-III integrating-factor no-go theorem (connecting to `arXiv:2612.18980v1`, 11 Dec 2026), proves the weak-washout asymptotic coefficient $9\pi^2/64$, and audits cosmological $\eta_B \leftrightarrow Y_B \leftrightarrow N_{B-L}$ conversions with Planck 2018 (`arXiv:1807.06209`) and ACT DR6 (`arXiv:2503.14452`), including `arXiv:2504.07819` (`PRD` 114, 2026; `settled[0]`) and Dutta Eq. (8).
- **Dynamic primary-source audit** (`data/audit_report.json`): `13` `checked_by_calculation` entries (`8` programmatically flagged, zero hardcoded `verified`/`confirmed` booleans) and `18` `manual_reading_only` entries.

All parameter points below use NuFIT 7.0 (`arXiv:2612.27390v1`, 16 Dec 2026) visually inspected Table 2 values (`ATM-IC23` baseline: NO $\Delta m_{21}^2 = 7.451\times 10^{-5}\,\mathrm{eV}^2$, $\Delta m_{31}^2 = +2.514\times 10^{-3}\,\mathrm{eV}^2$, $\sin^2\theta_{12} = 0.3039$, $\sin^2\theta_{23} = 0.480$, $\sin^2\theta_{13} = 0.02240$, $\delta_{\mathrm{CP}} = 207^\circ$; IO $\Delta m_{21}^2 = 7.438\times 10^{-5}\,\mathrm{eV}^2$, $|\Delta m_{32}^2| = 2.526\times 10^{-3}\,\mathrm{eV}^2$, $\sin^2\theta_{12} = 0.3034$, $\sin^2\theta_{23} = 0.553$, $\sin^2\theta_{13} = 0.02245$, $\delta_{\mathrm{CP}} = 287^\circ$) and $v = 246.21965/\sqrt{2} = 174.10358\,\mathrm{GeV}$, $M_{\mathrm{Pl}} = 1.22089\times 10^{19}\,\mathrm{GeV}$, $g_* = 106.75$.

---

## Theorem 1 — Exact 3-RHN Convex-Duality CP-Asymmetry Bound, BDP Refinement, and 3-RHN vs 2-RHN Decoupling Discontinuity

**Statement.** In the hierarchical Type-I seesaw with three right-handed neutrinos and active masses $0 < m_{\min} < m_{\mathrm{mid}} < m_{\max}$, the Casas–Ibarra orthogonality relation $R^\top R = I_3$ and effective neutrino mass $\tilde m_1 = t = \sum_{j=1}^3 m_j |R_{1j}|^2$ constrain the normalized one-loop unflavored CP asymmetry ($C_{\mathrm{DI}} = \frac{3M_1}{16\pi v^2}$):

$$\frac{|\epsilon_1^{\mathrm{hier}}|}{C_{\mathrm{DI}}} = \frac{1}{t}\left|\mathrm{Im}\!\sum_{j=1}^3 m_j^2 R_{1j}^2\right|.$$

Writing $R_{1j}^2 = u_j + i v_j$ ($r_j = \sqrt{u_j^2 + v_j^2}$), maximizing $\sum_j m_j^2 v_j / t$ over $\sum_j u_j = 1$, $\sum_j v_j = 0$, and $\sum_j m_j r_j \le t$ is a **convex second-order cone program (SOCP)**.

**Proof.** Introducing Lagrange multipliers $(\alpha, \beta, \lambda > 0)$ for the constraints,

$$\mathcal{L} = \sum_{j=1}^3 \left(m_j^2 v_j + \alpha u_j + \beta v_j - \lambda m_j \sqrt{u_j^2 + v_j^2}\right) - \alpha + \lambda t.$$

For every active index ($r_j > 0$), stationarity yields $\lambda m_j u_j / r_j = \alpha$ and $\lambda m_j v_j / r_j = m_j^2 + \beta$, implying the dual feasibility condition

$$\phi(m_j^2) \equiv m_j^2 + \frac{\alpha^2 + \beta^2}{m_j^2} + 2\beta - \lambda^2 \le 0,$$

with equality on active indices. Since $\phi''(s) = 2(\alpha^2 + \beta^2)/s^3 > 0$ (verified symbolically by SymPy) for all $s > 0$ whenever $(\alpha, \beta) \neq (0, 0)$, $\phi$ is strictly convex in $s = m_j^2$. Hence, when equality holds at $m_{\min}^2$ and $m_{\max}^2$, the middle mass satisfies $\phi(m_{\mathrm{mid}}^2) < 0$ strictly, forcing **$R_{1,\mathrm{mid}}^* \equiv 0$** identically by complementary slackness. (Verified across all 20 benchmark points in `results_t1.json` with strictly positive slack `0.0025` to `0.9717` and duality gap $\le 8.25\times 10^{-79}$.)

With $R_{1,\mathrm{mid}} = 0$, the remaining pair $(a, b) = (m_{\min}, m_{\max})$ satisfies $R_{1a} = \cos z$, $R_{1b} = \sin z$ ($z = x + iy$). SymPy confirms the exact identities $|{\cos z}|^2 = (\cosh 2y + \cos 2x)/2$, $|{\sin z}|^2 = (\cosh 2y - \cos 2x)/2$, and $\mathrm{Im}(\sin^2 z) = \frac{1}{2}\sin(2x)\sinh(2y)$. Setting $D = b - a$, $S = b + a$, $w = D\cos 2x$, and $\cosh 2y = (2t + w)/S$ yields

$$\mathcal{B}_2(a, b; t) = \frac{2}{t}\max_{w \in I}\sqrt{H(w)}, \qquad H(w) = \frac{(D^2 - w^2)\bigl((w + 2t)^2 - S^2\bigr)}{16},$$

on $I = [\max(-D, S - 2t), D]$. On $J = [\max(0, S - 2t), D]$, SymPy verifies

$$\frac{d^2}{dw^2}\ln H(w) = -\frac{1}{(D-w)^2} - \frac{1}{(D+w)^2} - \frac{1}{(w+2t-S)^2} - \frac{1}{(w+2t+S)^2} < 0,$$

so $H'(w) = 0$ (a cubic in $w$) has a unique root $w^* \in J$, certified to 80 dps by 260 Arb bisections. In 2,000 random $SO(3,\mathbb{C})$ trials at $(0.01, 0.013210, 0.051127)\,\mathrm{eV}$, `max(|eps|/B2) = 0.99492872` with `0` violations.

**Exact refinement of BDP (2003) Eq. (23) and BDP (2004) Footnote 4.** Buchmüller, Di Bari, & Plümacher (`hep-ph/0302092v2`, Eq. (23)) derived

$$\frac{\epsilon_1^{\max,\mathrm{BDP}}}{C_{\mathrm{DI}}} = m_3\!\left[1 - \frac{m_1}{m_3}\sqrt{1 + \frac{m_3^2 - m_1^2}{t^2}}\right]$$

by imposing $x_3 = \mathrm{Re}(R_{13}^2) = 0$. As noted in BDP (`hep-ph/0401240`, p. 37, Footnote 4, citing Hambye et al. `hep-ph/0312203`), $x_3 = 0$ holds only as $m_1 \to 0$. However, Footnote 4 remarks that Eq. (144) approximates the maximum "within about 20% also in the quasi-degenerate case for the relevant values of $\tilde m_1$." Expanding both $\mathcal{B}_2(a, b; t)$ and $\epsilon_1^{\max,\mathrm{BDP}}$ at $t = a(1 + \varepsilon)$ as $\varepsilon \to 0^+$ (verified in SymPy):

$$\mathcal{B}_2 = \sqrt{b^2 - a^2}\,\varepsilon + \mathcal{O}(\varepsilon^2), \qquad \frac{\epsilon_1^{\max,\mathrm{BDP}}}{C_{\mathrm{DI}}} = \frac{b^2 - a^2}{b}\,\varepsilon + \mathcal{O}(\varepsilon^2),$$

so the exact near-threshold ratio **diverges** in the quasi-degenerate limit:

$$\lim_{t \to a^+}\frac{\mathcal{B}_2(a, b; t)}{\epsilon_1^{\max,\mathrm{BDP}}/C_{\mathrm{DI}}} = \frac{b}{\sqrt{b^2 - a^2}} = \frac{m_3}{\sqrt{\Delta m_{31}^2}}.$$

Explicit 80-dps Arb-certified $SO(3,\mathbb{C})$ witnesses:

| $m_1$ [eV] | $t = \tilde m_1$ [eV] | $\mathcal{B}_2$ exact [eV] | BDP Eq. (23) [eV] | Excess | $x_3^*$ exact | Footnote 4 $m_1/(2t)$ | Limit $m_3/\sqrt{\Delta m_{31}^2}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 0.020 | 0.024577 | 0.024137 | +1.82% | 0.0382 | 0.2500 | 1.020× |
| 0.05 | 0.055 | 0.004333 | 0.003151 | **+37.50%** | 0.0935 | 0.4545 | 1.412× |
| 0.05 | 0.080 | 0.014190 | 0.011801 | +20.24% | 0.3269 | 0.3125 | 1.412× |
| 0.10 | 0.101 | 0.000487 | 0.000222 | **+119.54%** | 0.0389 | 0.4950 | 2.231× |
| 0.20 | 0.202 | 0.000457 | 0.000120 | **+280.54%** | 0.1443 | 0.4950 | **4.112×** |

(Note that the explicit witness $(m_1, t) = (0.05, 0.055)\,\mathrm{eV}$ has $m_2 = 0.0507396\,\mathrm{eV}$, $m_3 = 0.0708096\,\mathrm{eV}$, $R_{21} = 0$, duality gap $\le 8.25\times 10^{-79}$, and strict middle-mass KKT slack `0.03454`.)

**Exact 3-RHN $\to$ 2-RHN decoupling discontinuity.** As $m_{\min} \to 0^+$ with $R_{1,\mathrm{lightest}}$ free, choosing $R_{1,\max} = \sqrt{t/m_{\max}}\,e^{i\pi/4}$, $R_{1,\mathrm{mid}} = 0$, and $R_{1,\min} = \sqrt{1 - i t/m_{\max}}$ attains $\mathcal{B}_2(0^+, m_{\max}; t) = m_{\max}$ (100% of Davidson–Ibarra) for **all** $t > 0$. By contrast, in strict 2-RHN ($R_{1,\mathrm{lightest}} \equiv 0$), the active pair jumps to $(m_{\mathrm{mid}}, m_{\max})$, capping the asymmetry at $m_{\max} - m_{\mathrm{mid}}$ as $t \to \infty$:

- **NO (NuFIT 7.0 `ATM-IC23`):** $m_2 = 0.00863192\,\mathrm{eV}$, $m_3 = 0.05013980\,\mathrm{eV}$; asymptotic jump $m_3/(m_3 - m_2) = \mathbf{1.2080\times}$ (`1.82×` at $t = 0.02\,\mathrm{eV}$, `7.44×` at $t = 0.01\,\mathrm{eV}$).
- **IO (NuFIT 7.0 `ATM-IC23`):** $m_1 = 0.04951384\,\mathrm{eV}$, $m_2 = 0.05025933\,\mathrm{eV}$; asymptotic jump $m_2/(m_2 - m_1) = \mathbf{67.4177\times}$ (**`121.32×`** at $t = 0.06\,\mathrm{eV}$, **`710.41×`** at $t = 0.05\,\mathrm{eV}$).

Imposing the decoupling cap $|R_{13}|^2 \le \rho_{\max}$ in IO at $t = 0.06\,\mathrm{eV}$ yields a continuous convex interpolation from strict 2-RHN (`0.000414 eV`, `1.00×`) at $\rho_{\max} = 0$, to `0.000829 eV` (`2.00×`) at $\rho_{\max} = 0.01$, `0.010783 eV` (`26.03×`) at $\rho_{\max} = 0.25$, `0.040324 eV` (`97.33×`) at $\rho_{\max} = 1.0$, and `0.050124 eV` (`99.73%` of DI) at $\rho_{\max} = 1.5$.

**Equivalence with Dutta (`arXiv:2609.20033v1`) Eq. (23).** Eliminating $\sinh(2y)$ in terms of $k = (\mathrm{Im}\,\sin^2 z)^2$ and $r = \tan^2 x$ produces the quartic $P(r) = k S^2(1+r)^4 - r[(2t + D + (2t-D)r)^2 - S^2(1+r)^2] = 0$, whose double-root condition $P(r^*) = P'(r^*) = 0$ reproduces $\mathcal{B}_2(a, b; t)$ identically to 80 dps across all 5 tested NO/IO points (`abs_diff <= 3.38e-80`, double-root residual `<= 1.87e-78`).

---

## Theorem 2 — Fixed-PMNS Flavored CP-Asymmetry & Ellipsoid Atlas (NuFIT 7.0)

In minimal 2-RHN Type-I seesaw, the mixing isometry $U \in \mathbb{C}^{3\times 2}$ is **not free** as in `#1892`, but fixed to $U = U_{\mathrm{PMNS}}^{(\mathrm{act})}\mathrm{diag}(1, e^{i\alpha/2})$ (columns 2, 3 for NO; columns 1, 2 for IO), leaving only $(z = x + iy, \alpha, \delta_{\mathrm{CP}})$ at fixed NuFIT 7.0 angles and masses.

Using Davidson–Nardi–Nir (`arXiv:0802.2962`, Eqs. (5.13)–(5.14)) with $x_2 = M_2^2/M_1^2 > 1$, $g_{\mathrm{DNN}}(x_2) = \sqrt{x_2}[(1-x_2)^{-1} + 1 - (1+x_2)\ln((1+x_2)/x_2)]$, $h_{\mathrm{DNN}}(x_2) = (1-x_2)^{-1}$, and $r(x_2) = h_{\mathrm{DNN}}/g_{\mathrm{DNN}} \in (0, 1)$, factoring $C_r = (M_2 / (8\pi v^2))(-g_{\mathrm{DNN}}(x_2)) > 0$ (which approaches $C_{\mathrm{DI}}$ as $x_2 \to \infty$) gives

$$\frac{\epsilon_\beta}{C_r} = -\frac{\mathrm{Im}\!\bigl(A_\beta^* B_\beta (G + r G^*)\bigr)}{t}, \qquad G = A^\dagger B = -a\cos^* z\sin z + b\sin^* z\cos z.$$

SymPy verifies exact $\alpha$-independence of both $t = |A|^2$ and $G$, the identity $\sin^* z\cos z = (\sin 2x - i\sinh 2y)/2$, and exact cancellation of the $r$-dependent term in the flavor sum $-\mathrm{Im}(G(G+rG^*))/t = (b^2-a^2)\mathrm{Im}(\sin^2 z)/t$ (40-dps residual `0.0`). Reversing the sign of $r$ leaves the total unchanged (`sum_diff = 0.0`) while shifting the flavor vector by norm `0.01021` at $M_2/M_1 = 2$.

Global optimization over $(x, y, \alpha)$ at fixed NuFIT 7.0 `ATM-IC23` best fit (with Brent-refined `#1892` free-$U$ support function evaluated at the **same** $(t, p)$):

| Ordering, $t$ | Direction $c$ | $M_2/M_1 = \infty$ Fixed [eV] | `#1892` same $p$ [eV] | Tightening vs `#1892` | $M_2/M_1 = 2$ Fixed [eV] | Tightening vs `#1892` |
|---|---|---:|---:|---:|---:|---:|
| NO, 0.05 eV | $e$ | 0.002343 | 0.013213 | **-82.3%** | 0.003039 | **-73.7%** |
| NO, 0.05 eV | $\mu$ | 0.026313 | 0.040165 | -34.5% | 0.027840 | -26.4% |
| NO, 0.05 eV | $\tau$ | 0.026622 | 0.038863 | -31.5% | 0.027473 | -24.3% |
| NO, 0.05 eV | $e+\mu$ | 0.025453 | 0.040613 | -37.3% | 0.027461 | -28.4% |
| NO, 0.05 eV | total | 0.038312 | 0.038312 | 0.0% | 0.038312 | 0.0% |
| NO, 0.05 eV | NNRR (31) | 0.007921 | 0.015088 | **-47.5%** | 0.008025 | **-51.1%** |
| IO, 0.06 eV | $e$ | 0.013719 | 0.014205 | -3.4% | 0.008599 | -4.3% |
| IO, 0.06 eV | $\mu$ | 0.006517 | 0.011960 | **-45.5%** | 0.004109 | **-45.7%** |
| IO, 0.06 eV | $\tau$ | 0.007996 | 0.012782 | -37.4% | 0.005049 | -37.6% |
| IO, 0.06 eV | $e+\mu$ | 0.007813 | 0.012746 | -38.7% | 0.004868 | -39.7% |
| IO, 0.06 eV | total | 0.000414 | 0.000414 | 0.0% | 0.000414 | 0.0% |
| IO, 0.06 eV | NNRR (31) | 0.006039 | 0.009716 | -37.8% | 0.003784 | -38.2% |

For NO flavor $e$, the small reactor angle $|U_{e3}|^2 = 0.02240$ suppresses $|\epsilon_e|/C_{\mathrm{DI}}$ to `0.002343`, **`87.35%`** below Abada et al. (`hep-ph/0605281`) Eq. (23) $b\sqrt{p_e} = 0.018520$. Conversely, in IO, $|\epsilon_e|/C_{\mathrm{DI}} = 0.013719$ is **`33.1×` larger** than the unflavored 2-RHN IO cap `0.000414`. Across the entire NuFIT 7.0 $3\sigma$ range of $\delta_{\mathrm{CP}}$ (`[117°, 406°]` NO, `[209°, 346°]` IO), $\max|\epsilon_e|$ is strictly invariant (since $\delta_{\mathrm{CP}}$ in $U_{e3} = s_{13}e^{-i\delta_{\mathrm{CP}}}$ is absorbed by $\alpha \to \alpha - 2\delta_{\mathrm{CP}}$), while $\max|\epsilon_\tau|$ shifts by only `5.4%` (NO) and `0.28%` (IO). `ATM-tables` agrees with `ATM-IC23` within `< 1.6%`.

**Purely-flavored locus ($\mathrm{Im}\,z = 0 \implies \sum_\beta \epsilon_\beta \equiv 0$).** At $y = 0$, $G = \frac{1}{2}(b-a)\sin 2x$ is purely real, giving $\max|\epsilon_\tau|/C_{\mathrm{DI}} = 0.007779$ (`0.19×` unflavored cap) in NO and `0.000094` (`0.13×` unflavored cap) in IO.

**Review `#1900` benchmark reproduced to 30+ digits (80-dps Arb).** At $a=1, b=3, t=2, p=(1/2, 1/2, 0), M_2/M_1 = 2$: $r = 0.371153016691609710\ldots$, $w_K = 1.065459556117902383\ldots$, $T_K = 1.315074181084555061\ldots$, $R_K = 1.313790796341684821\ldots$, and missing-midpoint radial deficit `0.096033849508600292...`.

---

## Theorem 3 — Onsager-Symmetric Spectator Matrices & Coupled 1-/2-/3-Flavor Boltzmann $M_1^{\min}(\tilde m_1)$ Phase Boundaries

Solving the SM chemical-equilibrium linear system (strong sphaleron, weak sphaleron, hypercharge neutrality with Higgs boson weight $2$, active Yukawas, and decoupled RH/CKM relations) in SymPy reproduces **every single rational entry** of NNRR (`hep-ph/0601084` Eqs. (31)–(33)) identically:

- **$T < 10^5\,\mathrm{GeV}$ (Eq. 33):** $C^\ell_{\mathrm{NNRR}} = \frac{1}{711}\begin{pmatrix}221&-16&-16\\-16&221&-16\\-16&-16&221\end{pmatrix}$, $C^H_{\mathrm{NNRR}} = \frac{8}{79}(1,1,1)$.
- **$10^5 < T < 10^9\,\mathrm{GeV}$ (Eq. 32; `t,b,c,s,mu,tau` in eq, `u_R=d_R`, `e_R=0`):** $C^\ell_{\mathrm{NNRR}} = \frac{1}{2148}\begin{pmatrix}906&-120&-120\\-75&688&-28\\-75&-28&688\end{pmatrix}$, $C^H_{\mathrm{NNRR}} = \frac{1}{358}(37,52,52)$. Note $2C^\ell_{\mathrm{NNRR}}$ matches Abada Eq. (54) (`151/179, -20/179, -25/358, 344/537, -14/537`) identically.
- **$10^9 < T < 10^{12}\,\mathrm{GeV}$ (Eq. 31; `t,b,tau` in eq, `u_R=d_R=s_R=c_R`):** $C^\ell_{\mathrm{NNRR}} = \frac{1}{460}\begin{pmatrix}196&-24\\-9&156\end{pmatrix}$, $C^H_{\mathrm{NNRR}} = \frac{1}{230}(41,56)$. Note Abada Eq. (56) reports $417/589 = 0.7080$ vs $2C^\ell_{\mathrm{NNRR},aa} = 196/230 = 0.8522$ (`-16.9%` / `AUD-11b`: `20.37%` relative to `417/589`).

In the Boltzmann inverse-decay rate $\ell_\alpha + H \leftrightarrow N_1$, the washout is proportional to $2(\mu_{\ell_\alpha} + \mu_H)/T = -\sum_\beta C_{\mathrm{eff},\alpha\beta} N_{\Delta_\beta}$ with $C_{\mathrm{eff}} = 2C^\ell_{\mathrm{NNRR}} + C^H_{\mathrm{NNRR}}$ (checked against the no-spectator limit $C^\ell = \frac{1}{2}I, C^H = 0 \implies C_{\mathrm{eff}} = I$). Every single $C_{\mathrm{eff}}$ obeys exact **Onsager reciprocity** ($C_{\mathrm{eff}} = C_{\mathrm{eff}}^\top \succ 0$):

- $T < 10^5$: $\frac{1}{711}\begin{pmatrix}514&40&40\\40&514&40\\40&40&514\end{pmatrix}$ ($\lambda_{\min} = 2/3$).
- $10^5\text{–}10^9$: $\begin{pmatrix}339/358&6/179&6/179\\6/179&422/537&64/537\\6/179&64/537&422/537\end{pmatrix}$ ($\lambda_{\min} = 2/3$).
- $10^9\text{–}10^{12}$: $\begin{pmatrix}237/230&16/115\\16/115&106/115\end{pmatrix}$ ($\lambda_{\min} = 0.8267$).

Solving the coupled flavored kinetic equations ($N_1^{\mathrm{eq}}(z) = \frac{1}{2}z^2 K_2(z)$, $D(z) = K_{\mathrm{tot}} z K_1/K_2$, $W_{\mathrm{ID},\alpha}(z) = \frac{1}{4}K_\alpha z^3 K_1(z)$, $W_{\Delta L=2}(z) = 0.186\, z^{-2}(M_1/10^{10}\,\mathrm{GeV})(\bar m/\mathrm{eV})^2$, $m_* = 1.070314\times 10^{-3}\,\mathrm{eV}$) with batched 2400-step A-stable Crank–Nicolson screening and SciPy `Radau` re-certification (`rtol=1e-9`), cross-checked by an independent zero-dependency ISO C++17 Crank–Nicolson solver (16,000 steps; `K_1/K_2` rel err `6.83e-16`, 1-/2-/3-flavor ODE max rel err **`1.54e-6`**, step-halving `8.80e-8`):

| Model / Regime | Optimal $\tilde m_1$ [eV] | $M_1^{\min}$ [GeV] | Self-consistent? | Key mechanism / comparison |
|---|---:|---:|---|---|
| 2-RHN NO, 1-flavor (zero init) | 0.015 | $7.619\times 10^{10}$ | **No** ($< 10^{12}$) | Dutta Eq. (26) gives $7.063\times 10^{10}$ ($v=174$); only self-consistent at $\tilde m_1 \gtrsim 0.25\,\mathrm{eV}$ |
| 2-RHN NO, 2-flavor (NuFIT 7.0 + $C_{\mathrm{eff}}$) | 0.020 | **$2.235\times 10^{10}$** | **Yes** | $3.4\times$ below 1-flavor; `p = [0.902, 0.098]` |
| 2-RHN NO, 3-flavor (NuFIT 7.0 + $C_{\mathrm{eff}}$) | 0.015 | $1.937\times 10^{10}$ | **No** ($> 10^9$) | Cannot reach 3-flavor regime |
| 2-RHN IO, 1-flavor (zero init) | 0.080 | $2.394\times 10^{13}$ | Yes | Suppressed by $m_2 - m_1 = 7.45\times 10^{-4}\,\mathrm{eV}$ |
| 2-RHN IO, 2-flavor (NuFIT 7.0 + $C_{\mathrm{eff}}$) | 0.100 | **$4.941\times 10^{10}$** | **Yes** | **`484.5×` below 1-flavor IO**, **`2,024×` below Dutta "$10^{14}$"**; $\tau$-aligned `p = [0.980, 0.020]` |
| 2-RHN IO, 2-flavor (thermal init) | 0.060 | **$2.674\times 10^{10}$** | **Yes** | Control check at $t=0.06\,\mathrm{eV}$ |
| 2-RHN IO, 3-flavor (NuFIT 7.0 + $C_{\mathrm{eff}}$) | 0.100 | $3.067\times 10^{10}$ | **No** ($> 10^9$) | Cannot reach 3-flavor regime |
| 3-RHN unflavored ($m_1 = 0$) | 0.001 | $6.236\times 10^9$ | Borderline | Peak $\eta_B = 8.63\times 10^{-6}$; fails at $m_1 = 0.15\,\mathrm{eV}$ ($\max\eta_B = 3.03\times 10^{-10}$) |

**Controls (`ATM-IC23` vs `ATM-tables` and spectator closure):** At $t = 0.05\,\mathrm{eV}$ (NO, 2-flavor), `ATM-tables` gives $4.295\times 10^{10}\,\mathrm{GeV}$ vs `ATM-IC23` $4.308\times 10^{10}\,\mathrm{GeV}$ (`0.3%`); dropping spectators gives $4.041\times 10^{10}\,\mathrm{GeV}$; and **omitting $C^H$** while keeping only $C^\ell$ gives $1.268\times 10^{10}\,\mathrm{GeV}$ (a spurious **`3.4×` drop**, demonstrating the necessity of Onsager-symmetric $C_{\mathrm{eff}}$). For `kappa_f` vs Dutta Eq. (15): in strong washout ($\tilde m_1 = 0.00863\text{–}1.0\,\mathrm{eV}$), the pure inverse-decay ODE matches Eq. (15) to `-3.4%` to `+9.2%`; in weak washout ($\tilde m_1 = 10^{-5}\,\mathrm{eV}$), the pure inverse-decay ODE gives `0.000115` (matching our analytic $9\pi^2 K^2 / 64 = 0.000121$) whereas Eq. (15) gives `0.00303` because Giudice et al.'s fit includes $\Delta L = 1$ thermal scattering production of $N_1$.

*(Convention note on Dutta Fig. 2: `2609.20033` Eq. (2) writes $\langle H \rangle = (v/\sqrt{2}, 0)^\top$ yet Eq. (22) prints $\epsilon_{\mathrm{DI}} = 3M_1 m_3/(16\pi v^2)$ rather than $3M_1 m_3/(8\pi v^2)$; using $v = 174.1\,\mathrm{GeV}$ yields $7.063\times 10^{10}\,\mathrm{GeV}$, while $v = 246.2\,\mathrm{GeV}$ doubles it to $\sim 1.41\times 10^{11}\,\mathrm{GeV}$ — either way, well below the $10^{12}\,\mathrm{GeV}$ tau-Yukawa threshold.)*

---

## Theorem 4 — Width-Regulated Resonant Cutoff & Finite-$M_2/M_1$ Validity Boundary

Directly addressing review `#1900`, the Pilaftsis–Underwood regulated self-energy $f_S^{\mathrm{reg}}(x, \xi) = \sqrt{x}(1-x)/[(1-x)^2 + \xi^2]$ ($\xi = M_2\Gamma_2/M_1^2$) obeys exact ratio $|f_S^{\mathrm{reg}}/f_S^{\mathrm{bare}}| = (x-1)^2/[(x-1)^2 + \xi^2]$ and relative error $\xi^2/[(x-1)^2 + \xi^2]$. Setting $d = x - 1 > 0$, SymPy derives the exact peak cubic $-d^3 - 2d^2 + 3\xi^2 d + 2\xi^2 = 0$, giving $d^* = \xi + \mathcal{O}(\xi^2)$, $g_{\mathrm{peak}} = \frac{1}{2\xi}(1 + \xi/2 + \mathcal{O}(\xi^2))$, and Cauchy–Schwarz self-energy ceiling $|\epsilon_1^{\mathrm{self,reg}}|_{\mathrm{peak}} \le \frac{1}{2\sqrt{1+d^*}} \le \frac{1}{2}$ (strictly $< 1$ unitarity).

At $\tilde m_2 = 0.05014\,\mathrm{eV}$, the 1% (10%) non-resonant breakdown boundary is $\delta M/M_1 = 3.27\times 10^{-7}$ ($9.87\times 10^{-8}$) at $M_1 = 10^9\,\mathrm{GeV}$, $3.27\times 10^{-5}$ ($9.87\times 10^{-6}$) at $10^{11}\,\mathrm{GeV}$, and $0.0322$ ($0.00982$) at $10^{14}\,\mathrm{GeV}$. Finite-hierarchy enhancement relative to $x\to\infty$: `4.10847×` ($r=0.8500$) at $M_2/M_1 = 1.1$, `1.19747×` ($r=0.3712$) at $2.0$, `1.02342×` ($r=0.1357$) at $5.0$, `1.00563×` ($r=0.0670$) at $10.0$, and `1.00006×` ($r=0.0067$) at $100.0$ (with regulator error $\le 4.8\times 10^{-12}$ at $M_1 = 10^{11}\,\mathrm{GeV}$ for all $M_2/M_1 \ge 2$).

---

## Theorem 5 — Exact $(N_g, N_H)$ Sphaleron Chemistry, Sakharov-III No-Go, and Cosmological $\eta_B$–$Y_B$ Audit

- **Exact sphaleron coefficients (SymPy linear equilibrium solver):**
  - Symmetric phase ($T > T_c$, general $N_g, N_H$): $c_{\mathrm{sph}}^{\mathrm{sym}} = \frac{8N_g + 4N_H}{22N_g + 13N_H}$, yielding **`28/79`** ($0.354430$) for SM $(3, 1)$ and **`8/23`** for $(3, 2)$.
  - Broken phase ($T < T_c$, $\mu_H = 0$, $W^\pm$ boson weight $6$, $Q_{\mathrm{em}} = 0$): **`12/37`** ($0.324324$, all 3 light generations) and **`30/97`** ($0.309278$, heavy top decoupled).
- **Exact Sakharov-III no-go:** Substituting $N_1(z) \equiv N_1^{\mathrm{eq}}(z)$ into $\frac{dN_{B-L}}{dz} = \epsilon_1 D(z)(N_1 - N_1^{\mathrm{eq}}) - W(z)N_{B-L}$ yields $N_{B-L}(z) = C_1 \exp(-\int W\,dz)$, forcing $N_{B-L}(z) \equiv 0$ identically from $N_{B-L}(z_0) = 0$ for all $\epsilon_1$ and $W \ge 0$ (exemplified physically by `arXiv:2612.18980v1`, 11 Dec 2026). For zero initial abundance and $K \ll 1$, integrating by parts yields $\kappa_f \sim (\int_0^\infty W_{\mathrm{ID}}\,dz)^2 = \frac{9\pi^2}{64}K^2 \approx 1.38791\,K^2$ (matching `ode_z = 0.000115` vs `0.000121` at $K = 0.00934$).
- **Exact $\eta_B \leftrightarrow Y_B \leftrightarrow N_{B-L}$ conversion (80-dps Arb):** Using entropy density scaling $g_{*S}(T_0) = 2 + \frac{7}{8}\cdot 2 N_{\mathrm{eff}}(4/11)^1$ (exponent $1$, not $4/3$):
  - $N_{\mathrm{eff}} = 3$: $g_{*S}(T_0) = 43/11 = 3.909091$, $s_0/n_{\gamma,0} = 7.039434$.
  - $N_{\mathrm{eff}} = 3.044$: $g_{*S}(T_0) = 3.937091$, $s_0/n_{\gamma,0} = 7.089856$.
  - Planck 2018 (`arXiv:1807.06209`, $\Omega_b h^2 = 0.0224 \pm 0.0001$): $\eta_B = 6.1354\times 10^{-10}$, $Y_B = 8.6537\times 10^{-11}$, requiring $|\epsilon_1|\kappa_f = 6.4062\times 10^{-8}$.
  - ACT DR6+Planck+DESI (`arXiv:2503.14452`, $\Omega_b h^2 = 0.0226 \pm 0.0001$): $\eta_B = 6.1901\times 10^{-10}$ (`+0.89%`), $Y_B = 8.7310\times 10^{-11}$, requiring $|\epsilon_1|\kappa_f = 6.4634\times 10^{-8}$.
  - Dutta (`arXiv:2609.20033v1`) Eq. (8): exact $\frac{3}{4}\cdot\frac{28}{79}/\frac{2387}{86} = 0.0095772$ (`-0.24%` vs `0.0096`; note $f = 2387/86 = 108.5/(43/11)$ includes $N_1$ dof).
  - Liu & Wu (`arXiv:2504.07819`, *Phys. Rev. D* 114, 2026; `settled[0]`) Eq. (17): SM symmetric `0.012979` ($N_{\mathrm{eff}}=3$) / `0.013072` ($3.044$) matches `0.013` within `0.55%`, whereas adding the real singlet $S$ and 2 RHNs ($g_{*S} = 111.25$) with broken-phase freeze-out ($c_{\mathrm{sph}} = 12/37$, $N_{\mathrm{eff}} = 3.044$) gives **`0.011478` (`-11.71%`)**.

---

## Independent Verification & Dynamic Audit Summary

- **Zero-dependency ISO C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`) cross-check:** `T1=9.37e-15`, `T2=1.11e-16`, `T3_K=6.83e-16`, `T3_ODE=1.54e-06` (coupled 1-/2-/3-flavor Crank–Nicolson), `T3_SH=8.80e-08`, `T4=1.69e-16`, `T5=1.81e-16`.
- **Adversarial tamper suite:** `32/32` rejected (`manifest.json` SHA-256, math/physics bounds, Onsager reciprocity, `g_{*S}(T_0)` entropy exponent, audit flag/boolean injection, and `python3 -O` exit `2`).
- **Dynamic audit (`data/audit_report.json`):** `13` `checked_by_calculation` (`8` flagged: `AUD-01`, `AUD-02`, `AUD-05`, `AUD-06`, `AUD-08`, `AUD-10`, `AUD-11b`, `AUD-12`; `5` unflagged: `AUD-03`, `AUD-04`, `AUD-07`, `AUD-09`, `AUD-11`) and `18` `manual_reading_only`.
- **Honest limitations:** Pure hierarchical decay Boltzmann equations omit flavor off-diagonal density-matrix coherence across transition windows ($M_1 \sim 10^{9}, 10^{12}\,\mathrm{GeV}$), thermal masses, $\Delta L = 1$ scattering rates inside the ODE (quantified separately via `AUD-04`), and $N_2$-dominated leptogenesis. Non-perturbative EWBG bubble-wall transport (`inspirehep 41dd6153`, *PPNP* 150, 2026) and gravitational-wave probes (`arXiv:2504.07819`) are audited at the conversion/scope level rather than re-simulated on the lattice.
