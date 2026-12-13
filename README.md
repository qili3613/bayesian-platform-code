# Borrowing non-concurrent controls for event-rate endpoints in platform trials

R and Stan code for the simulation study and case study in "Borrowing non-concurrent controls for event-rate endpoints in platform trials: a calendar-time negative binomial model with a robust mixture prior" (Qingbin Li).

## Requirements

- R 4.3.3 with MASS 7.3-60.0.1, splines and parallel
- rstan 2.32.5 (Stan 2.32.2), only for scripts 12 and 28
- Python 3 with matplotlib and numpy, only for script 21

## Layout

- `R/`: functions that the scripts load. `sim_base.R`, `sim_main.R`, `sim_adaptive.R`, `sim_region.R`, `sim_arm_trends.R` and `sim_misspec.R` simulate platform trials. `fit_methods.R` holds the calendar-time negative binomial model, the robust mixture prior and the comparator methods. `fit_btm.R` holds the time-machine-style comparator.
- `stan/calnb.stan`: the calendar-time model in Stan. `stan/calnb_mix.stan` adds the 2-component prior on the bias term.
- `scripts/`: numbered in run order. Results go to `results/` and figures to `figures/`.

## How to run

Run every script from the top folder of the repository. The numbers after each command are the repetitions used in the paper.

| Step | Command | Paper section |
|---|---|---|
| 1 | `Rscript scripts/01_main_scenarios.R 1000` | 4.1, Supporting Information S6 |
| 2 | `Rscript scripts/02_spline_variants.R 1000` | 4.1, Supporting Information S6 |
| 3 | `Rscript scripts/03_false_positive_check.R 4000` | 4.1, Supporting Information S3 |
| 4 | `Rscript scripts/04_prior_tuning.R tune 1000` (first tuning set) and `Rscript scripts/04_prior_tuning.R valid 1000` (second selection set, used to choose the prior and not an independent validation) | 2.4, 4.2, Supporting Information S1 |
| 5 | `Rscript scripts/05_adaptive_designs.R 1000` | 4.2, Supporting Information S2 |
| 6 | `Rscript scripts/06_small_trials.R 1000 3000` (needs step 5) | 4.2, Supporting Information S2 |
| 7 | `Rscript scripts/07_overdispersion_region.R 1000` | 4.2, Supporting Information S3 and S4 |
| 8 | `Rscript scripts/08_arm_trends.R 1000` | 4.4, Supporting Information S9 |
| 9 | `Rscript scripts/09_arm_trend_check_model.R 1000` | 2.5, 4.4, Supporting Information S9 |
| 10 | `Rscript scripts/10_case_study.R` | 5, Supporting Information S11 |
| 11 | `Rscript scripts/11_case_study_reps.R 1000` | 5, Supporting Information S11 |
| 12 | `Rscript scripts/12_stan_check.R 200 100` | Supporting Information S5 |
| 13 to 20 | `Rscript scripts/13_summary_main_scenarios.R` and so on. Script 15 takes `tune` or `valid`. Script 16 takes `results/complex_parts` or `results/small_parts`. | Tables |
| 21 | `python3 scripts/21_figures.py` | Figures 1 to 3 |
| 22 | `Rscript scripts/22_misspecification.R 1000` | 4.3, Supporting Information S7 |
| 23 | `Rscript scripts/23_btm_main_scenarios.R 1000` | 2.7, Supporting Information S8 |
| 24 | `Rscript scripts/24_numerical_checks.R 200` | 2.2, Supporting Information S5 |
| 25 to 27 | `Rscript scripts/25_summary_misspec.R`, `26_summary_btm_main.R` (needs step 1) and `27_summary_numerical.R` | Tables |
| 28 | `Rscript scripts/28_stan_mixture_check.R 40` | 2.4, Supporting Information S5 |
| 29 | `Rscript scripts/29_summary_case_study.R` | 5, Supporting Information S11 |
| 30 | `Rscript scripts/30_combined_scenarios.R 1000` | 4.3, Supporting Information S7 |
| 31 | `Rscript scripts/31_summary_combined.R` | 4.3, Supporting Information S7 |
| 32 | `Rscript scripts/32_restart_exact.R` | 2.2, 2.4, Supporting Information Table S5.4 |
| 33 | `Rscript scripts/33_eta_posterior_sd.R` | 2.4 |
| 34 | `Rscript scripts/34_panel_scenarios.R 1000` | 3.3, 4.3, Supporting Information S12 and S13 |
| 35 | `Rscript scripts/35_case_study_null.R 1000` | 5, Supporting Information S11 |

The case study uses a placebo base rate of 0.737, chosen so that the simulated placebo rate is 1.22 exacerbations per year.
