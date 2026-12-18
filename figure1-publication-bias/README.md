# Figure 1b — publication bias in the human chrono-immunotherapy literature

Small-study-effect tests and trim-and-fill adjustment of the time-of-day
immune checkpoint inhibitor meta-analysis of Inoue et al., *JAMA Netw Open*
2026.

## Quick start

```
python3 publication_bias.py
```

Requires `numpy` and `scipy`. It runs in under a second and writes to
`results/`.

## What the script does

For overall survival and progression-free survival separately:

1. Converts each study's hazard ratio and 95% CI to a log HR and standard
   error, `SE = [ln(upper) − ln(lower)] / (2 × 1.96)`.
2. Pools the studies with a DerSimonian-Laird random-effects model.
3. Tests for small-study effects with Egger's regression test and Begg's rank
   correlation test.
4. Imputes symmetry-restoring studies by Duval & Tweedie trim-and-fill (L0
   estimator, missing studies assumed on the null side) and re-pools.

The funnel plots in Figure 1b were drawn in GraphPad Prism, not here. The
imputed points are written to `results/trim_and_fill_imputed_points.csv` so
they can be replotted — these are the points shown in red in the figure.

## Files

```
publication_bias.py                       the analysis
data/extracted_hazard_ratios.csv          per-study hazard ratios
results/publication_bias_summary.csv      one row per outcome
results/trim_and_fill_imputed_points.csv  the imputed studies
```

### `data/extracted_hazard_ratios.csv`

Hazard ratios read from the forest plots of Inoue et al. 2026 (Figure 2 for
overall survival, Figure 3 for progression-free survival).

| Column | Description |
|---|---|
| `study` | first author and year |
| `ref_source` | figure the estimate was read from |
| `cancer` | tumour type |
| `outcome` | `OS` or `PFS` |
| `hr`, `lcl`, `ucl` | hazard ratio and 95% confidence limits, early vs late dosing |
| `hr_type` | whether the published estimate was adjusted or unadjusted |
| `in_inoue` | `1` if the study is in the Inoue meta-analysis |

The file also contains eight rows with `in_inoue = 0` (grey-literature studies
unique to Landré et al., *ESMO Open* 2024) and the columns `in_landre`,
`landre_hr_same_study`, `source_type` and `huang_z_group`. These supported
sensitivity analyses that are **not reported in the paper**. The script uses
only the rows with `in_inoue = 1`, so those extra rows and columns do not
affect anything below; they are kept as a record of what was extracted.

## Values reported in the paper

A successful run prints these:

| Outcome | *k* | Random-effects HR | Egger *p* | Begg *p* | Imputed | Adjusted HR |
|---|---|---|---|---|---|---|
| Overall survival | 27 | 0.61 (0.53–0.71) | 0.255 | 0.114 | 6 | 0.69 (0.59–0.81) |
| Progression-free survival | 22 | 0.65 (0.57–0.74) | 0.046 | 0.019 | 6 | 0.71 (0.62–0.81) |

The Egger and Begg *p*-values quoted in the Results are the
progression-free survival ones.

## Environment

Developed and run under Python 3.8 with numpy 1.24 and scipy 1.10 on macOS.
