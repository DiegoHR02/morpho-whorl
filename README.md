# morpho-whorl

**Coupled two-scale Fortran 2023 + OpenMP simulation engine for floral organogenesis, 3D morphoelastic petal buckling, and steric-elastic whorl canalization.**

## 1. Scientific Motivation & Governing Model

Floral organ number (merosity) and arrangement (aestivation) emerge from the interplay between sequential primordium initiation on the floral meristem and the simultaneous three-dimensional elastic deformation of growing organs. `morpho-whorl` couples two established physical theories into a single analytically differentiable dynamical framework:

1. **Sequential primordium initiation and mutual repulsion in 2D** (Kitazawa & Fujimoto, 2015):
   - Primordium $i$ initiates at meristem radius $r = R_0$ every plastochron $\tau$ at the global angular minimum of the temporally decaying initiation potential:
     $$U_{\mathrm{ini}}(\theta) = \sum_{j=1}^{i-1} \exp\bigl[-\alpha(i - j - 1)\bigr]\exp\!\left(-\frac{d_{ij}}{\lambda_{\mathrm{ini}}}\right) \quad \bigl(+\,U_{\mathrm{contact}}\text{ if }\texttt{couple\_ini = .true.}\bigr).$$
   - Active primordia ($r_k \ge R_0$) interact post-initiation via isotropic exponential repulsion:
     $$U_{g,k}(r_k,\theta_k) = \sum_{j \neq k}\exp\!\left(-\frac{d_{kj}}{\lambda_g}\right).$$

2. **Reduced-order 3D elastic deformation of thin lenticular petals** (Liang & Mahadevan, 2011):
   - Each organ $k$ matures as a function of dimensionless age $s_k = t/\tau - (k - 1)$ with geometric size envelope $\phi_{\mathrm{size}}(s_k) = \phi_0 + (1 - \phi_0)(1 - e^{-s_k/\tilde{\tau}_g})$ and marginal differential growth forcing $\beta_g(s_k) = \beta_g^{\max}(1 - e^{-s_k/\tilde{\tau}_g})$.
   - Dimensionless principal curvatures $(\bar{\kappa}_{x,k}, \bar{\kappa}_{y,k})$ are solved to machine precision from the inhomogeneous Föppl–von Kármán (FvK) lenticular quintic polynomial (Eq. 21 of Liang & Mahadevan, 2011) reformulated in the shifted variable $\delta = 1 - \nu + \beta \in (0, 2)$ to prevent cancellation near deep post-buckling.
   - Each curved lamina is mapped to $M = 3\,n_{\mathrm{axial}}$ 3D quadrature nodes (midrib + left/right margins) via closed-form, singularity-free $\mathrm{sinc}$ arc integration.

3. **Smooth $C^2$ 3D steric-elastic contact potential**:
   $$U_{\mathrm{contact}}(k, j) = \frac{k_{\mathrm{contact}}}{M_k M_j} \sum_{p=1}^{M_k}\sum_{q=1}^{M_j} \frac{w_p w_q}{\gamma}\max\!\left(0,\,1 - \frac{D_{kp,jq}}{R_{k,p} + R_{j,q}}\right)^{\gamma}, \qquad \gamma \in \{3, 5/2\}.$$
   - **Exact uncoupled limit:** Setting $k_{\mathrm{contact}} = 0$ reproduces Kitazawa & Fujimoto (2015) identically to machine precision ($0.000 \times 10^0$ deviation).
   - **Three symmetry breakings relative to $U_g$:** (i) heterochronic age asymmetry ($s_k \neq s_j$), (ii) non-central 3D azimuthal torque lever arms, and (iii) non-monotonic curvature reversal across the FvK threshold $\beta_g^*$.
   - **Time integration:** Supports both deterministic 4th-order Runge–Kutta (RK4, exact continuum drift limit of $P_{\mathrm{MP}} = 0$) and thread-safe joint-2D Metropolis Monte Carlo (`xorshift128` PRNG + Fisher–Yates visitation shuffle).

---

## 2. Verified Numerical Evidence

All numerical kernels are verified against analytical limits and finite differences (23/23 unit tests passing in strict `debug` and optimized `opt` builds with zero compiler warnings under `gfortran-16 -std=f2023`):

| Verification / Benchmark | Quantitative Result | Source Dataset / Test |
| :--- | :--- | :--- |
| Lenticular FvK quintic residual (2,268 cases, $m \in [0, 0.99]$) | $\max|Q| = 3.11 \times 10^{-14}$, $\max\text{FvK} = 2.13 \times 10^{-14}$ | `test/test_liang_shell.f90` |
| Analytical 3D contact gradients vs. central finite differences | $\max|\nabla U_c - \text{FD}| \le 4.45 \times 10^{-12}$ ($\gamma = 3, 2.5$) | `test/test_contact_grad.f90` |
| Global azimuthal torque conservation & fast symmetric kernel | $|\sum_k \tau_{c,k}| = 8.67 \times 10^{-19}$; fast vs. ref $9.02 \times 10^{-17}$ | `test/test_contact_grad.f90` |
| High-res 2D phase map (`121 x 61`, `couple_ini = .true.`, $k_c = 200$) | Closed bud ($\beta_g=0.2$): $M=4$ expands $39.5\% \to 83.8\%$; open petal ($\beta_g=2.5$): $M=5$ restores to $49.5\%$ ($0.0\%$ $M=2$, $0.0\%$ deterministic $M=3$) | `data/hires_phase_cpl_summary.csv` |
| Canopy-clearance linear scaling law across $k_c \in \{50, 100, 200, 500\}$ | $\bar{\kappa}_{x,2}^{\mathrm{crit}}(G) = c_0(k_c) + c_1(k_c)\,G$, $R^2 = 0.980\text{--}0.9995$ ($>99\%$ of $B_5^{(c)}$ from Petal 2) | `data/study1_kc_invariance.csv` |
| Stochastic FvK crossover transect (1,620 Metropolis MC runs) | $P(M=5) = 0.50$ at $\beta_g^{50\%} = 1.145\text{--}1.200$ (just above $\beta_g^* \approx 1.06$) | `data/sens_mc_fvk_transect.csv` |
| *Silene coeli-rosa* pentamerous canalization ($N = 200$, $\beta_{\mathrm{MC}} = 10^4$) | Control $P(M=5) = 38\% \pm 3\%$ ($H = 1.90 \pm 0.06$ bits, $\Delta\theta_{2,3} = 91.9^\circ \pm 34.3^\circ$) vs. Closed bud $90\%\text{--}100\%$ ($H = 0.00\text{--}0.57$ bits, $100\%$ quincuncial `EIEIA`, $\Delta\theta_{2,3} = 127.6^\circ \pm 13.3^\circ$) | `data/study3_mc_hires200.csv` |
| Polymorphic canalization ($\alpha = 0.5$, $N = 200$, $\beta_{\mathrm{MC}} = 10^4$) | Control $H = 2.08 \pm 0.07$ bits $\to$ Closed bud $0.00$ bits ($100\%$ $M=4$); Open petal $1.43 \pm 0.12$ bits ($73\%$ $M=5$, $99.3\%$ `EIEIA`) | `data/study3_mc_hires200.csv` |

---

## 3. Repository Structure

```text
morpho-whorl/
├── Makefile                    # Strict debug (-fcheck=all -ffpe-trap) and OpenMP opt builds
├── src/
│   ├── mod_kinds.f90           # IEEE real64 / int32 / int64 precision & mathematical constants
│   ├── mod_liang_shell.f90     # Pure lenticular FvK quintic solver & 3D sinc node projection
│   ├── mod_params.f90          # Derived parameter types & Fortran namelist (.nml) I/O
│   ├── mod_potentials.f90      # Pure U_ini, U_g, C^2 3D U_contact, fast symmetric gradients
│   ├── mod_integrator.f90      # Pure RK4 continuum ODE & thread-safe Metropolis MC engine
│   ├── mod_diagnostics.f90     # Merosity classifier, divergence angles, radial barriers, E/I/A aestivation
│   └── mod_io.f90              # Structured CSV export & slice summary aggregation
├── app/
│   ├── run_single.f90          # Single-flower diagnostic & radial barrier profile U_tot(r)
│   ├── run_sweep.f90           # OpenMP 2D/3D parametric sweep driver (phase_2d, elastic_fvk, heterochrony, phi0, size)
│   ├── run_sensitivity_suite.f90 # Convergence (n_axial x dt), Hertzian gamma=2.5, psi0, MC transect & beta_mc
│   ├── run_semianalytical_b5.f90 # Exact ODE bisection vs. B5=0 & per-neighbor decomposition
│   ├── run_study1_kc_invariance.f90 # Canopy-clearance slope scaling across k_c in {50, 100, 200, 500}
│   ├── run_mc_check.f90        # 10-case x 20-replicate RK4 vs. Metropolis MC verification
│   ├── run_mc_canalization.f90 # 12,600-run MC entropy H(M), variance & aestivation map
│   └── run_mc_hires200.f90     # N = 200 high-precision MC ensembles with Miller-Madow & jackknife SE
├── test/
│   ├── test_liang_shell.f90    # 5 unit tests (L, pitchfork, 2,268 quintic solves, sinc, Jacobian)
│   ├── test_contact_grad.f90   # 11 unit tests (k_c=0 limit, FD gradients, torque, B_k, fast kernel, phi0)
│   └── test_kitazawa_limit.f90 # 7 unit tests (Kitazawa Figs. 2-4, RK4 vs. MC, Silene, 3D smoke)
├── configs/                    # Reproducible Fortran namelist (.nml) configurations for all runs
└── data/                       # Frozen numerical simulation CSV datasets (reproducible outputs)
```

---

## 4. Build, Test, and Reproducibility

### Requirements
- GNU Fortran compiler with Fortran 2023 and OpenMP support (tested with `gfortran-16` / GCC 16.0.1 on Ubuntu 24.04 LTS / WSL2; override compiler with `make FC=gfortran`).

### Compile & Run Unit Tests
```bash
# Strict Fortran 2023 debug build with runtime bounds & FPE traps (23/23 tests)
make test-debug

# Optimized OpenMP build & verification (23/23 tests)
make test-opt

# Build all simulation executables
make MODE=opt apps
```

### Reproduce Key Simulations
```bash
# 1. Single-flower radial barrier profiles (Control, Closed Bud, Pre-buckling, Open Petal)
./bin/run_single configs/profile_ctrl.nml data/profile_ctrl
./bin/run_single configs/profile_bud_cpl.nml data/profile_bud_cpl
./bin/run_single configs/profile_open_cpl.nml data/profile_open_cpl

# 2. High-resolution 2D phase map (121 x 61, 36,905 points) & FvK buckling maps
./bin/run_sweep configs/hires_phase_cpl.nml
./bin/run_sweep configs/hires_fvk_cpl.nml
./bin/run_sweep configs/hires_fvk_post.nml

# 3. Sensitivity, convergence, semi-analytical scaling, and N = 200 Metropolis MC canalization
./bin/run_sensitivity_suite
./bin/run_semianalytical_b5
./bin/run_study1_kc_invariance
./bin/run_mc_hires200
```

---

## 5. Key Scientific References

- **Kitazawa, M. S., & Fujimoto, K. (2015).** A dynamical phyllotaxis model to determine floral organ number. *PLOS Computational Biology*, 11(5), e1004145.
- **Kitazawa, M. S., & Fujimoto, K. (2020).** Perianth phyllotaxis is polymorphic in the basal eudicot *Anemone* and *Eranthis* species. *Frontiers in Ecology and Evolution*, 8, 70.
- **Liang, H., & Mahadevan, L. (2011).** Growth, geometry, and mechanics of a blooming lily. *Proceedings of the National Academy of Sciences (PNAS)*, 108(14), 5516–5521.
- **Ronse De Craene, L. P. (2018, 2024).** Understanding the role of floral development in the evolution of angiosperm flowers / Heterochrony and mechanical forces in floral evolution. *Journal of Plant Research*, 131, 367–393; 137.
- **Iwamoto, A., et al. (2024).** Mechanical forces exerted on floral primordia with a novel experimental system modify floral morphology. *Journal of Plant Research*, 137, 763–771.
- **Trinh, D.-C., et al. (2024).** *Arabidopsis* floral buds are locked through stress-induced sepal tip curving. *Nature Communications*, 15.

---

## License

Released under the [MIT License](LICENSE).
