# Multi-Year Capital Expenditure Optimization (`capexmilp`)

**Open-source Mixed-Integer Linear Programming (MILP) and Budgeted Robust Optimization prototype** for 5-year facility capital planning across a network of ring-fenced property portfolios, solved end-to-end with **HiGHS** in R.

Calibrated on real building attributes from the **FY 2025 GSA Federal Real Property Profile (FRPP)** (VA Northeast regional slice: **24 ring-fenced campuses**, **320 buildings**, **1,108 major systems** across Roof, HVAC, Envelope, and Elevator trades).

### Live Deliverables
- **[Executive Slide Deck (Reveal.js)](https://joelrmath.github.io/capexmilp/slides/capex_slides.html)** — 18-slide visual walkthrough from reactive compliance to shock-tested capital plans.
- **[Full Technical Report (Quarto HTML)](https://joelrmath.github.io/capexmilp/capex_milp.html)** — Complete mathematical formulations, polyhedral tightening theory, empirical audits, and annotated HiGHS solver trace.

---

## Results at a Glance (24-Campus Portfolio, 5-Year Horizon)

All models below are evaluated on a consistent contractor setup-fee basis relative to a feasible **Compliance-Only** baseline (mandatory life-safety deadlines met on time, zero discretionary spending):

| Stage | Mechanism Added | Systems Replaced | Trade Visits | Bulk Discounts | Net Savings vs. Compliance | ±20% Breach Rate (10k Runs) | Solver Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **0. Compliance-Only** | Mandatory deadlines only | 30 | 24 | $0.0M | $0.0M | Unbuffered | Baseline |
| **Model 0** | 5-year lifecycle timing (unbatched) | 213 | 138 | $0.0M | +$41.6M *(+$65.8M fee-free)* | Unbuffered | Optimal (0.66 s) |
| **Model 1a** | Siloed contractor batching | 143 | 52 | $0.0M | **+$55.4M** | Unbuffered | Optimal (1.85 s) |
| **Model 1b** | Regional bulk waves + No-Harm fairness | 168 | 56 | $60.0M (7 waves) | **+$73.5M** | 94.1%–100.0% | Optimal (0.01% gap) |
| **Model 2a** | Siloed Bertsimas–Sim protection (±20%, ε=5%) | 143 | 54 | $0.0M | **+$38.3M** | Protected | Optimal (5.91 s) |
| **Model 2b** | Robust regional waves + No-Harm fairness | 165 | 59 | $51.3M (6 waves) | **+$56.1M** | **0.0%–2.8%** | Optimal (0.0099% gap) |

**Headline Findings:**
1. **Coordination pays for overrun insurance:** Adding ±20% cost-overrun protection trims projected savings by $17.4M (`1b → 2b`), yet retaining 6 coordinated bulk-discount waves adds +$17.8M back over siloed robust planning (`2a → 2b`)—leaving **fully protected Model 2b (+$56.1M)** ahead of **unprotected siloed Model 1a (+$55.4M)** with zero campus losers (**No-Harm** satisfied on all 24 campuses).
2. **Stress-tested across 50,000 scenarios:** Inside the ±20% design envelope (uniform, extreme, and trade-correlated shocks), Model 2b collapses portfolio reserve breaches from **94%–100%** to **0%–2.8%** ($0.0M 95th-percentile shortfall). Even under an unmodeled systemic crisis (correlated shocks skewed to +35%), Model 2b cuts tail unplanned emergency draws (CVaR95) by **85%** ($168.9M → $25.3M).

---

## Optimization & Engineering Highlights

- **Exact RLT Linearization (Model 1b):** Replaces bilinear discount and participation products ($w_{i,t} = x_{i,t} z_{m,t}$, $u_{e,m,t} = y_{e,m,t} z_{m,t}$) with lifted continuous variables—adding only 20 portfolio binaries while eliminating fractional threshold leakage.
- **Exact Adversarial Cutting Planes (Model 2b):** Replaces 2,433 continuous Bertsimas–Sim dual variables (which stalled monolithic branch-and-cut at a 7.85% gap) with exact lifted extreme-point row generation, restoring sparse matrix structure (~41k nonzeros).
- **Domain Reduction & Valid Inequalities:** Combines robust all-discount entity floors (pruning 3,094 dominated binary variables) with 2-nonzero one-wave-off cuts ($j_e + \Delta_{e,m,t} z_{m,t} \ge J_e^{(-m,t)}$), provably fixing key waves before branching and certifying global optimality to a **0.0099% gap** in HiGHS.

---

## Repository Structure

```text
capexmilp/
├── R/
│   ├── model0_core.R                   # Model 0 MILP builder & single-campus solver
│   ├── model1_core.R                   # Models 1a & 1b (RLT, Entity-Floor cuts, No-Harm)
│   ├── model2_core.R                   # Models 2a & 2b (Bertsimas-Sim, adversarial & wave cuts)
│   ├── 01_extract_frpp.R               # Extracts VA Northeast slice from GSA FRPP dataset
│   ├── 02_verify_model0.R              # Algebraic & no-arbitrage unit tests
│   ├── 03_calibrate_va_frpp.R          # Lifecycle, Weibull wear-out & reserve calibration
│   ├── 04_run_model0_va_examples.R     # Model 0 empirical run across 24 campuses
│   ├── 05_model0_results_visuals.R     # Model 0 report figures
│   ├── 06_benchmark_model0_vs_heuristics.R  # Worst-First & Smart Greedy benchmarks
│   ├── 07_benchmark_visuals_model0.R   # Benchmark figures
│   ├── 08_sensitivity_model0.R         # One-way parameter sensitivity sweeps
│   ├── 09_sanity_tests_model1.R        # Model 1 algebraic & fairness verification
│   ├── 10_apply_model1_va.R            # Certified Model 1a & 1b solves
│   ├── 11_model1_results_visuals.R     # Model 1 report figures
│   └── 13_stress_test_m1_m2.R          # 50,000-scenario Monte Carlo stress test (5 regimes)
├── data/
│   └── processed/                      # Cached .rds outputs for fast report/slide rendering
├── docs/
│   ├── capex_milp.qmd / .html          # Full technical report
│   ├── figures/                        # Static figures for Models 0–1
│   └── slides/                         # Reveal.js slide deck (capex_slides.qmd / .html)
├── LICENSE                             # MIT License
└── README.md
```

---

## Reproducibility & Quick Start

**Requirements:** R ($\ge 4.3$), Quarto ($\ge 1.4$), and the following R packages:

```r
install.packages(c("highs", "Matrix", "dplyr", "tidyr", "tibble", "ggplot2", "scales", "patchwork", "here", "knitr"))
```

Because certified `.rds` outputs are cached in `data/processed/`, you can re-render the report and slide deck directly without waiting for full MILP and Monte Carlo runs:

```bash
quarto render docs/capex_milp.qmd
quarto render docs/slides/capex_slides.qmd
```

To rebuild from raw federal data, download the **FY 2025 GSA FRPP Civilian Public Dataset** (`frpp_public_dataset_fy25_final.xlsx`) from [GSA.gov](https://www.gsa.gov/policy-regulations/policy/real-property-policy-division-overview/asset-management/federal-real-property-profile-frpp/frpp-open-data-set) into `data/raw/` and run the numbered scripts in `R/` sequentially.

---

## License & Author

- **License:** Code and documentation are released under the [MIT License](LICENSE). Underlying building attributes derive from the public-domain FY 2025 GSA FRPP dataset.
- **Author:** Joël R. Pradines, Ph.D. — [Portfolio](https://joelrmath.github.io) · [OR Prototypes](https://joelrmath.github.io/ORProto) · [LinkedIn](https://www.linkedin.com/in/joelrp/)
