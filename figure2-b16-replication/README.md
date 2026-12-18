# Figure 2f, 2g — B16 melanoma anti-PD-1 chrono-immunotherapy replication

A preregistered, blinded replication: anti-PD-1 given at ZT1, ZT13, or ZT1 +
24 h to C57BL/6J mice bearing subcutaneous B16-OVA melanoma tumours.

**Preregistration:** https://doi.org/10.17605/OSF.IO/NHMDQ

## Quick start

```r
# from this folder
install.packages(c("mmrm", "emmeans", "interval", "survival"))
source("analysis.R")
```

or from a terminal:

```
Rscript analysis.R
```

It takes a few seconds and writes to `results/` and `figures/`. There is
nothing to edit and no arguments to pass.

## What the script does

| Part | Analysis | Where it appears |
|---|---|---|
| 1 | MMRM of log tumour volume, treatment arms only, to day 23 | Results; Figure 2f |
| 1 | Spearman test for a longitudinal trend across arms at day 18 | Methods |
| 2 | Interval-censored survival analysis, endpoint 1000 mm³, overall and pairwise | Results; Figure 2g |

The repeated-measures two-way ANOVA, the log-scale endpoint and AUC one-way
ANOVAs, and the spider plots (Figure 2b–e) were done in GraphPad Prism
(v11.2.0) and are not reproduced here.

### Part 1 — MMRM

Log-transformed tumour volumes to day 23 post-inoculation, as prespecified.
The untreated arm is excluded from all statistical analysis; it existed only
to confirm that treatment was working. Days measured in fewer than two mice
per arm are dropped, which removes day 19 (measured only in two ZT1 mice at
euthanasia), leaving days 10, 13, 16, 18, 20, 21, 22 and 23.

Treatment arm, day (as a categorical factor) and their interaction are fixed
effects. Within-mouse correlation is modelled with the covariance structure
having the lowest AIC among compound symmetry, AR1, heterogeneous AR1 and
unstructured; unstructured wins. Fixed effects are tested by joint Wald
statistics with Kenward-Roger degrees of freedom.

### Part 2 — Interval-censored survival

Tumours were measured intermittently, so the day a tumour passed 1000 mm³ is
known only to lie between two measurement days. Each mouse contributes the
interval (last day measured below 1000 mm³, first day measured at or above
it]; a mouse never reaching the endpoint is right-censored at its last
measurement. Arms are compared with an interval-censored log-rank test based
on the NPMLE of the survival function (`interval::ictest`, `logrank1` scores,
score test), overall and for each pair of arms.

Because three pairwise comparisons are made, Holm-adjusted *p*-values are
reported next to the raw ones.

## Files

```
analysis.R                      the whole analysis, start to finish
data/
  tumour_volumes.csv            tidy tumour measurements (the script's only input)
  raw/
    unblinded_tumour_measurements.xlsx   original wide-format record
results/                        created by the script
figures/                        created by the script
```

### `data/tumour_volumes.csv`

One row per mouse per measurement day. Days on which a mouse was not measured
are simply absent.

| Column | Description |
|---|---|
| `mouse_id` | unique mouse, as `arm_Ccage_Mmouse` |
| `arm` | `untreated`, `ZT1`, `ZT13`, or `ZT25` |
| `cage` | cage number (1–10) |
| `mouse` | mouse number within cage |
| `day` | days post tumour inoculation |
| `volume_mm3` | tumour volume, length × width × width × 0.5 |

`ZT25` is the arm dosed at ZT1 on the following day, written **ZT1+24** in the
paper. 48 mice: 15 per treatment arm and 3 untreated. This file is derived
from `data/raw/unblinded_tumour_measurements.xlsx` by unpivoting the day
columns and dropping empty cells; nothing else is changed.

Four mice (`ZT1_C1_M3`, `ZT1_C4_M2`, `ZT13_C10_M2`, `ZT25_C8_M1`) are complete
regressors, recorded as 0 mm³ continuously from day 28 to day 48.

### Outputs

| File | Contents |
|---|---|
| `results/mmrm_covariance_selection.csv` | AIC for each covariance structure |
| `results/mmrm_joint_wald_tests.csv` | joint Wald tests of the fixed effects |
| `results/mmrm_emmeans_by_day.csv` | estimated marginal means, log and mm³ scales |
| `results/untreated_geometric_means.csv` | untreated reference line for Figure 2f |
| `results/spearman_trend_day18.csv` | Spearman trend test |
| `results/survival_intervals.csv` | per-mouse censoring interval |
| `results/survival_logrank_tests.csv` | interval-censored log-rank tests, overall and pairwise |
| `results/survival_km_bounds.csv` | Kaplan-Meier bounds behind Figure 2g |
| `results/session_info.txt` | R and package versions used |
| `figures/fig2f_*.pdf`, `figures/fig2g_*.pdf` | plain-R versions of Figures 2f and 2g |

The figures in the paper were drawn in GraphPad Prism. The two PDFs here are
plain-R equivalents for checking that a re-run matches.

## Values reported in the paper

A successful run prints these:

| Quantity | Value |
|---|---|
| Covariance structure selected | Unstructured (AIC 226.57) |
| MMRM treatment arm | *F*(2, 42.0) = 1.096, *p* = 0.3437 |
| MMRM treatment arm × day | *F*(14, 51.2) = 1.703, *p* = 0.0840 |
| Spearman trend at day 18 | *ρ* = −0.0503, *p* = 0.7428 |
| Interval-censored log-rank, overall | *p* = 0.9683 |
| ZT1 vs ZT13 | *p* = 0.9478 (Holm 1.0000) |
| ZT1 vs ZT1+24 | *p* = 0.9572 (Holm 1.0000) |
| ZT13 vs ZT1+24 | *p* = 0.7746 (Holm 1.0000) |

## Environment

Developed and run under R 4.4.2 on macOS with `mmrm`, `emmeans`, `interval`
and `survival`. `results/session_info.txt` records the exact versions from the
most recent run.
