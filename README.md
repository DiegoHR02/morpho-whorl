# morpho-whorl

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25775293.svg)](https://doi.org/10.5281/zenodo.25775293)

**DOI:** https://doi.org/10.5281/zenodo.25775293

**Coupled Fortran 2023 + OpenMP simulation engine for floral organogenesis, 3D morphoelastic petal buckling, and steric-elastic whorl canalization.**

`morpho-whorl` couples two previously separate scales of floral morphogenesis:

1. **2D sequential meristem organogenesis** (Kitazawa & Fujimoto, 2015): time-decaying inhibitory initiation ($U_{\mathrm{ini}}$) and isotropic mutual repulsion ($U_g$) on an expanding circular floral meristem of radius $R_0$.
2. **3D thin-shell morphoelastic buckling** (Liang & Mahadevan, 2011): analytical Foppl-von Karman (FvK) lenticular shell curvature inversion driven by differential marginal growth ($\beta_g$), interacting across heterochronic primordia through a compactly supported $C^2$-smooth 3D steric contact potential ($U_{\mathrm{contact}}$).

In the limit $k_{\mathrm{contact}} = 0$, $U_{\mathrm{contact}} \equiv 0$ identically and the solver recovers the Kitazawa & Fujimoto (2015) model as an exact baseline.

---

## 1. Mathematical Model Summary

- **Initiation inhibition** at $r_i = R_0$:

$$U_{\mathrm{ini}}(\theta) = \sum_{j=1}^{i-1} \exp\bigl(-\alpha (i - j - 1)\bigr) \exp\left(-\frac{d_{ij}}{\lambda_{\mathrm{ini}}}\right) \quad \bigl(+ U_{\mathrm{contact}}\ \text{if}\ \texttt{couple\_ini = .true.}\bigr)$$

- **Total growth potential** governing primordium motion (deterministic RK4 continuum drift limit or joint-2D Gaussian Metropolis Monte Carlo):

$$U_{\mathrm{tot}} = U_g + U_{\mathrm{contact}}, \qquad U_g = \sum_{k < j} \exp\left(-\frac{d_{kj}}{\lambda_g}\right)$$

- **3D curved-lamina contact potential** across $M_k = 3 n_{\mathrm{axial}}$ surface quadrature nodes per petal ($n_{\mathrm{axial}} = 4$ in production sweeps; audited up to $n_{\mathrm{axial}} = 8$):

$$U_{\mathrm{contact}}(k, j) = \frac{k_{\mathrm{contact}}}{M_k M_j} \sum_{p=1}^{M_k} \sum_{q=1}^{M_j} \frac{w_p w_q}{\gamma} \max\left(0,\, 1 - \frac{D_{kp,jq}}{R_{k,p} + R_{j,q}}\right)^{\gamma}, \qquad \gamma \in \{3, 5/2\}$$

- **Heterochronic maturation** at dimensionless age $s_k = \max(0, \tilde{t} - (k - 1))$:

$$\phi_{\mathrm{size}}(s_k) = \phi_0 + (1 - \phi_0)\left(1 - e^{-s_k/\tilde{\tau}_g}\right), \qquad \beta_g(s_k) = \beta_g^{\max}\left(1 - e^{-s_k/\tilde{\tau}_g}\right)$$

  Instantaneous dimensionless curvatures $(\bar{\kappa}_{x,k}, \bar{\kappa}_{y,k})$ are obtained by solving the shifted-variable Liang-Mahadevan lenticular quintic ($\delta = 1 - \nu + \beta \in (0, 2)$) to machine precision, and mapped into 3D world coordinates via singularity-free `sinc` circular-arc projection with analytical gradients.

---

## 2. Scientific Evidence & Verified Quantitative Findings

All frozen CSV datasets in `data/` are 100% IEEE-finite (`all_finite = 1`) across more than 200,000 deterministic and stochastic trajectories, verified by 23/23 passing unit tests in both strict debug and `-O3 -fopenmp` builds.

| Verification / Result | Key Quantitative Evidence | Frozen Dataset |
| :--- | :--- | :--- |
| **Quintic FvK solver accuracy** | 2,268 cases: $\max \lvert Q \rvert = 3.11 \times 10^{-14}$, $\max \mathrm{FvK} = 2.13 \times 10^{-14}$, exact pitchfork $\beta_g^*$ | `test_liang_shell` (5/5) |
| **Analytical 3D gradients & torque** | $\max \lvert \nabla U_c - \mathrm{FD} \rvert \le 4.45 \times 10^{-12}$; global torque $\lvert \sum_k \tau_{c,k} \rvert = 8.67 \times 10^{-19}$ | `test_contact_grad` (11/11) |
| **Kitazawa & Fujimoto (2015) limit** | Exact $k_c = 0$ recovery of Figs. 2D-F, 3A ladder, RK4-MC match, *Silene* benchmark | `test_kitazawa_limit` (7/7) |
| **Buckling-driven $4 \leftrightarrow 5$ switch** | High-res $121 \times 61$ maps (`couple_ini = T`, $n_{\mathrm{axial}} = 4$): Closed bud expands $M = 4$ (39.5% to 83.8%); Open petal restores/expands $M = 5$ (49.5%, 6x at $\alpha = 0.5$); deterministic $M = 3 = 0.0\%$ | `data/hires_phase_cpl_summary.csv` |
| **Canopy-clearance scaling law** | $>99\%$ of $B_5^{(c)}$ from Petal 2; $\bar{\kappa}_{x,2}^{\mathrm{crit}}(G) = c_0(k_c) + c_1(k_c) G$ holds with $R^2 = 0.980\text{--}0.9995$ across $k_c \in \{50, 100, 200, 500\}$ ($n = 13$); proximal lever-arm migration $u_{\mathrm{eff}}: 0.835 \to 0.287$; ODE-free $\beta_g^{\mathrm{crit}}$ MAE $= 0.054$ | `data/study1_semianalytical_b5.csv`, `data/study1_kc_invariance.csv` |
| **Insensitivity to `couple_ini`** | Mean $\lvert \beta_{g,\mathrm{post}}^{\mathrm{crit}} - \beta_{g,\mathrm{cpl}}^{\mathrm{crit}} \rvert = 0.0285$ (max 0.0469) at $k_c = 200$; stochastic 50% crossing at $\beta_g^{50\%} = 1.145\text{--}1.200$ above $\beta_g^* = 1.06$ | `data/study1_semianalytical_b5.csv`, `data/sens_mc_fvk_transect.csv` |
| ***Silene coeli-rosa* pentamerous rescue** | $N = 200$ Metropolis MC ($\alpha = 3.0, \beta_{\mathrm{MC}} = 10^4$): $P(M = 5)$ jumps 37.5% to 89.5%-100% (100% quincuncial `EIEIA`) by blocking $M = 6$ and $M \ge 9$ escape; $\Delta\theta_{2,3} = 127.6^\circ \pm 13.3^\circ$ (vs. empirical $132^\circ$) | `data/study3_mc_hires200.csv` |
| **Mechanical canalization ($\alpha = 0.5$)** | $N = 200$ MC ($\beta_{\mathrm{MC}} = 10^4$): Miller-Madow entropy $\hat{H}_{\mathrm{MM}}(M)$ drops $2.078 \pm 0.071 \to 0.000$ bits in closed buds (100% $M = 4$); open petals lock 73.0% $M = 5$ (99.3% `EIEIA`) | `data/study3_mc_hires200.csv` |
| **Experimental dimensional scaling** | Exact $\beta_g = 2g(L/b_0)^2 = 32.66\,g$ ($3:1:0.1$); active heterochrony $\tilde{\tau}_g \in [1.0, 3.4]$ maps to 15-48 h (decouples $\ge 4$ d) and $F_c \sim 100\text{--}800\,\mu\mathrm{N}$, matching *Arabidopsis* force windows | `data/study2_physical_scaling.csv` |

---

## 3. Repository Structure

```text
morpho-whorl/
|-- Makefile                        # Build targets (opt, debug, test, clean)
|-- CITATION.cff                    # Machine-readable software citation metadata
|-- LICENSE                         # MIT License
|-- README.md                       # Project documentation
|-- src/                            # Pure Fortran 2023 physics and numerical core
|   |-- mod_kinds.f90               # IEEE real64 kinds and mathematical constants
|   |-- mod_liang_shell.f90         # Shifted lenticular FvK quintic + 3D sinc kinematics
|   |-- mod_params.f90              # Structured parameter types and namelist (.nml) I/O
|   |-- mod_potentials.f90          # U_ini, U_g, C^2 3D contact energy and fast analytical gradients
|   |-- mod_integrator.f90          # Deterministic RK4 ODE + thread-safe xorshift128 Metropolis MC
|   |-- mod_diagnostics.f90         # Merosity, radial barriers, aestivation (EIEIA/EIEI/IEIAE)
|   `-- mod_io.f90                  # Structured CSV export utilities
|-- app/                            # OpenMP parallel simulation drivers
|   |-- run_single.f90              # Single-flower trajectory and radial barrier profile diagnostic
|   |-- run_sweep.f90               # General OpenMP 2D/elastic phase-map sweep driver
|   |-- run_mc_check.f90            # RK4 vs. Metropolis MC robustness verifier
|   |-- run_sensitivity_suite.f90   # Convergence (n_axial x substeps), gamma, psi0, and MC transects
|   |-- run_semianalytical_b5.f90   # Study 1: B5 barrier decomposition & canopy-clearance bisection
|   |-- run_study1_kc_invariance.f90# Study 1B: Linear scaling invariance across k_c in {50,100,200,500}
|   |-- run_mc_canalization.f90     # Study 3: Global alpha=2.0 and Silene/polymorphic MC sweeps
|   `-- run_mc_hires200.f90         # Study 3B: High-precision N=200 MC with Miller-Madow + jackknife
|-- test/                           # Automated unit and regression verification suite (23 tests)
|   |-- test_liang_shell.f90
|   |-- test_contact_grad.f90
|   `-- test_kitazawa_limit.f90
|-- configs/                        # Reproducible Fortran namelist (.nml) parameter files
|-- data/                           # Frozen CSV simulation outputs and summary tables
`-- scripts/
    `-- make_figures.py             # Reproducible Matplotlib script exporting PDF/EPS/600 dpi TIFF
```

---

## 4. Build, Verification & Reproduction

### Requirements

- **Fortran compiler:** `gfortran-16` (or any Fortran 2023 compliant `gfortran` with OpenMP support; override via `make FC=gfortran`)
- **CPU:** Multi-core x86_64/ARM64 CPU (tested on Intel Core Ultra 7 155H, Ubuntu 24.04 LTS WSL2, 22 threads)
- **Python (optional, for figure generation only):** Python 3.12+ with `matplotlib`, `numpy`, and `pillow` (verified with `Python 3.12.3`, `matplotlib 3.11.2`, `numpy 2.6.0`, `pillow 13.0.0`)

### Compile & Run All Unit Tests

```bash
# Strict debug build (runtime bounds, SNaN init, FPE traps) + 23 unit tests
make test

# Optimized OpenMP build (-O3 -march=native -fopenmp)
make all
```

### Reproduce Key Simulations & Publication Figures

```bash
# 1. Single-flower radial barrier profiles (Control, Closed Bud, Pre-buckling, Open Petal)
./bin/run_single configs/profile_ctrl.nml     data/profile_ctrl
./bin/run_single configs/profile_bud_cpl.nml  data/profile_bud_cpl
./bin/run_single configs/profile_mid_post.nml data/profile_mid_post
./bin/run_single configs/profile_open_cpl.nml data/profile_open_cpl

# 2. High-resolution 2D phase maps and FvK elastic maps (121 x 61 grids, OpenMP)
./bin/run_sweep configs/hires_phase_cpl.nml data/hires_phase_cpl
./bin/run_sweep configs/hires_fvk_cpl.nml   data/hires_fvk_cpl

# 3. Numerical convergence (n_axial in {4,6,8}) and physical sensitivity suite
./bin/run_sensitivity_suite

# 4. Semi-analytical canopy-clearance law and stiffness invariance
./bin/run_semianalytical_b5
./bin/run_study1_kc_invariance

# 5. Global MC canalization (alpha=2.0) and high-precision N=200 Silene / polymorphic benchmarks
./bin/run_mc_canalization
./bin/run_mc_hires200

# 6. Reproduce all 5 figures locally in figures/ (gitignored per JRSI Open Data non-duplication policy)
python3 scripts/make_figures.py
```

---

## 5. Primary Scientific References

1. Kitazawa, M. S., & Fujimoto, K. (2015). A dynamical phyllotaxis model to determine floral organ number. *PLOS Computational Biology*, 11(5), e1004145. https://doi.org/10.1371/journal.pcbi.1004145
2. Kitazawa, M. S., & Fujimoto, K. (2020). Perianth phyllotaxis is polymorphic in the basal eudicot *Anemone* and *Eranthis* species. *Frontiers in Ecology and Evolution*, 8, 70. https://doi.org/10.3389/fevo.2020.00070
3. Liang, H., & Mahadevan, L. (2011). Growth, geometry, and mechanics of a blooming lily. *Proceedings of the National Academy of Sciences*, 108(14), 5516-5521. https://doi.org/10.1073/pnas.1007808108
4. Ronse De Craene, L. P. (2018). Understanding the role of floral development in the evolution of angiosperm flowers: clarifications from a historical and physico-dynamic perspective. *Journal of Plant Research*, 131, 367-393. https://doi.org/10.1007/s10265-018-1021-1
5. Ronse De Craene, L. P. (2024). The interaction between heterochrony and mechanical forces as main driver of floral evolution. *Journal of Plant Research*, 137, 697-717. https://doi.org/10.1007/s10265-024-01526-3
6. Iwamoto, A., Yoshioka, Y., Nakamura, R., Yajima, T., Inoue, W., & Nagakura, K. (2024). Mechanical forces exerted on floral primordia with a novel experimental system modify floral development in *Arabidopsis thaliana*. *Journal of Plant Research*, 137, 763-771. https://doi.org/10.1007/s10265-024-01557-w
7. Trinh, D.-C., Melogno, I., Martin, M., Trehin, C., Smith, R. S., & Hamant, O. (2024). *Arabidopsis* floral buds are locked through stress-induced sepal tip curving. *Nature Plants*, 10, 1258-1266. https://doi.org/10.1038/s41477-024-01760-6
8. Zhang, Y., Cohen, O. Y., Moshe, M., & Sharon, E. (2025). Geometrically frustrated rose petals. *Science*, 388, 520-524. https://doi.org/10.1126/science.adt0672

---

## License

Released under the [MIT License](LICENSE).
