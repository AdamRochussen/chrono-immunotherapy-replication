# =============================================================================
#  Time of day may not matter for immunotherapy administration
#  Adam M Rochussen, Salk Institute for Biological Studies
#
#  Reproduces the two analyses reported in the paper that were performed in R:
#
#    PART 1  Mixed model for repeated measures (MMRM) of log tumour volume,
#            treatment arms only, to day 23 post-inoculation      (Figure 2f)
#            - includes the Spearman trend test on day-18 volumes reported
#              in the Methods
#
#    PART 2  Interval-censored survival analysis, endpoint 1000 mm3,
#            overall and pairwise between arms                     (Figure 2g)
#
#  Every other analysis in the paper (repeated-measures two-way ANOVA,
#  endpoint and AUC one-way ANOVAs, cosinor fits, meta-analysis and
#  trim-and-fill) was performed in GraphPad Prism and is not reproduced here.
#
#  Usage:  Rscript analysis.R          (run from the repository root)
#
#  Input:  data/tumour_volumes.csv
#  Output: results/*.csv, results/session_info.txt, figures/*.pdf
# =============================================================================

## ---------------------------------------------------------------- settings --
ENDPOINT_DAY      <- 23     # last day included in the MMRM (pre-specified)
SURVIVAL_ENDPOINT <- 1000   # tumour volume (mm3) defining the survival event
MIN_PER_ARM       <- 2      # drop days with fewer than this many mice in an arm
ARMS              <- c("ZT1", "ZT13", "ZT25")   # ZT25 is ZT1 + 24 h

set.seed(1)

## ---------------------------------------------------------------- packages --
need <- c("mmrm", "emmeans", "interval", "survival")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) {
  stop("Missing package(s): ", paste(miss, collapse = ", "),
       "\nInstall with: install.packages(c(",
       paste0('"', miss, '"', collapse = ", "), "))", call. = FALSE)
}
suppressMessages({
  library(mmrm)
  library(emmeans)
  library(interval)   # also attaches survival
})

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

rule <- function(x) cat("\n", strrep("=", 74), "\n ", x, "\n", strrep("=", 74), "\n", sep = "")

## ------------------------------------------------------------------- data ---
# Long-format tumour measurements for all 48 mice (45 treated + 3 untreated).
# One row per mouse per measurement day; days with no measurement are absent.
vol <- read.csv("data/tumour_volumes.csv", stringsAsFactors = FALSE)
vol$arm <- factor(vol$arm, levels = c("untreated", ARMS))

rule("DATA")
cat("Mice:", length(unique(vol$mouse_id)), " measurements:", nrow(vol), "\n")
print(table(Arm = vol$arm[!duplicated(vol$mouse_id)]))


# =============================================================================
#  PART 1 -- MMRM of log tumour volume to day 23
# =============================================================================
rule("PART 1  MMRM of log tumour volume to day 23")

# The untreated arm is excluded from all statistical analysis: it existed only
# to confirm that treatment was successful.
mm <- vol[vol$arm %in% ARMS & vol$day <= ENDPOINT_DAY, ]
mm$arm <- droplevels(mm$arm)

# Drop any day not measured in at least MIN_PER_ARM mice in every arm. Day 19
# qualifies only in ZT1 (two mice measured at euthanasia) and so is dropped.
counts <- table(mm$day, mm$arm)
keep   <- rownames(counts)[apply(counts, 1, function(r) all(r >= MIN_PER_ARM))]
cat("Days available:", paste(sort(unique(mm$day)), collapse = ", "), "\n")
cat("Days retained :", paste(keep, collapse = ", "), "\n")
mm <- mm[as.character(mm$day) %in% keep, ]

# Zero volumes are set to 1 mm3 before log transformation (none occur on or
# before day 23, so this rule is inactive here; it is kept for transparency).
mm$log_volume <- log(pmax(mm$volume_mm3, 1))
mm$day        <- factor(mm$day, levels = sort(as.numeric(keep)))
mm$mouse_id   <- factor(mm$mouse_id)

cat("Mice:", nlevels(mm$mouse_id), " rows:", nrow(mm), "\n")

## -- covariance structure selected by lowest AIC -------------------------------
# Structures as pre-specified: compound symmetry, first-order autoregressive,
# heterogeneous first-order autoregressive (day-specific variances), and
# unstructured. Fitted with Kenward-Roger degrees of freedom throughout.
structures <- list(
  "Compound symmetry"          = log_volume ~ arm * day + cs(day | mouse_id),
  "Autoregressive (AR1)"       = log_volume ~ arm * day + ar1(day | mouse_id),
  "Heterogeneous AR1 (AR1H)"   = log_volume ~ arm * day + ar1h(day | mouse_id),
  "Unstructured"               = log_volume ~ arm * day + us(day | mouse_id)
)

fits <- lapply(structures, function(f)
  tryCatch(mmrm(f, data = mm, method = "Kenward-Roger"),
           error = function(e) NULL))
fits <- Filter(Negate(is.null), fits)

aic_tbl <- data.frame(structure = names(fits),
                      AIC = round(vapply(fits, AIC, numeric(1)), 2),
                      row.names = NULL)
aic_tbl <- aic_tbl[order(aic_tbl$AIC), ]
best_name <- aic_tbl$structure[1]
fit <- fits[[best_name]]

cat("\nCovariance structure selection (lowest AIC wins):\n")
print(aic_tbl, row.names = FALSE)
cat("Selected:", best_name, "\n")

## -- joint Wald tests of the fixed effects ------------------------------------
wald <- as.data.frame(anova(fit))
labels <- c(arm = "Treatment arm", day = "Day", "arm:day" = "Treatment arm x day")
wald <- wald[rownames(wald) %in% names(labels), , drop = FALSE]
wald <- data.frame(term = unname(labels[rownames(wald)]),
                   num_df   = wald$num_df,
                   denom_df = round(wald$denom_df, 3),
                   F        = round(wald$f_stat, 4),
                   p        = signif(wald$p_val, 4),
                   row.names = NULL)
cat("\nJoint Wald tests (Kenward-Roger):\n")
print(wald, row.names = FALSE)

## -- estimated marginal means by arm and day (Figure 2f) ----------------------
emm <- as.data.frame(emmeans(fit, ~ arm | day))
emm$day <- as.numeric(as.character(emm$day))
# back-transform from the log scale to geometric mean volume in mm3
emm$geom_mean_mm3 <- exp(emm$emmean)
emm$geom_lower    <- exp(emm$lower.CL)
emm$geom_upper    <- exp(emm$upper.CL)

# geometric mean of the untreated arm, shown as a reference line in Figure 2f
untr <- vol[vol$arm == "untreated" & vol$day <= ENDPOINT_DAY, ]
untr_gm <- aggregate(list(geom_mean_mm3 = untr$volume_mm3), by = list(day = untr$day),
                     FUN = function(v) exp(mean(log(pmax(v, 1)))))
untr_gm$n <- aggregate(untr$volume_mm3, list(untr$day), length)$x

## -- Spearman trend test on day-18 volumes (reported in Methods) --------------
# Tests for a simple longitudinal trend across ZT1 -> ZT13 -> ZT1+24 rather
# than the rhythmic pattern a circadian effect would produce.
d18 <- mm[as.numeric(as.character(mm$day)) == 18, ]
d18$zt <- as.numeric(sub("ZT", "", as.character(d18$arm)))
sp <- suppressWarnings(cor.test(d18$zt, d18$log_volume, method = "spearman", exact = FALSE))
cat(sprintf("\nSpearman trend across arms at day 18: rho = %.4f, p = %.4f (n = %d)\n",
            sp$estimate, sp$p.value, nrow(d18)))


# =============================================================================
#  PART 2 -- Interval-censored survival, endpoint 1000 mm3
# =============================================================================
rule("PART 2  Interval-censored survival to 1000 mm3")

# Tumours were measured intermittently, so the day a tumour passed 1000 mm3 is
# known only to lie between two measurements. Each mouse contributes the
# interval (last day measured below the endpoint, first day measured at or
# above it]. A mouse never reaching the endpoint is right-censored at its last
# measurement, written as (last day, Inf).
#
# Note: the event is taken from the FIRST crossing of the endpoint. Any later
# measurement is irrelevant, including the single 0 recorded for ZT13_C5_M4 on
# day 28 -- a bookkeeping entry for a mouse already euthanised at 2351 mm3,
# not a measurement of a regressed tumour.
make_interval <- function(d) {
  d <- d[order(d$day), ]
  i <- which(d$volume_mm3 >= SURVIVAL_ENDPOINT)[1]
  data.frame(mouse_id = d$mouse_id[1],
             arm      = as.character(d$arm[1]),
             left     = if (is.na(i)) max(d$day) else if (i == 1) 0 else d$day[i - 1],
             right    = if (is.na(i)) Inf else d$day[i],
             event    = !is.na(i),
             stringsAsFactors = FALSE)
}
surv_dat <- do.call(rbind, lapply(split(vol, vol$mouse_id), make_interval))
surv_dat$arm <- factor(surv_dat$arm, levels = c("untreated", ARMS))
surv_dat <- surv_dat[order(surv_dat$arm, surv_dat$mouse_id), ]
rownames(surv_dat) <- NULL

cat("Events / mice by arm:\n")
print(data.frame(
  arm      = levels(surv_dat$arm),
  n        = as.vector(table(surv_dat$arm)),
  events   = as.vector(tapply(surv_dat$event, surv_dat$arm, sum)),
  censored = as.vector(tapply(!surv_dat$event, surv_dat$arm, sum))), row.names = FALSE)

## -- interval-censored log-rank test, treatment arms only ---------------------
ic_test <- function(d) {
  ictest(Surv(left, right, type = "interval2") ~ arm, data = d,
         scores = "logrank1", method = "scoretest")
}

st <- droplevels(surv_dat[surv_dat$arm %in% ARMS, ])
ic <- ic_test(st)
cat(sprintf("\nOverall interval-censored log-rank test (ZT1 vs ZT13 vs ZT1+24): p = %.4f\n",
            ic$p.value))

## -- pairwise interval-censored log-rank tests (shown on Figure 2g) -----------
# The same test applied to each pair of arms in turn. Holm-adjusted p-values
# are given alongside the raw ones because three comparisons are made.
pairs <- combn(ARMS, 2, simplify = FALSE)
pairwise <- do.call(rbind, lapply(pairs, function(p) {
  sub <- droplevels(st[st$arm %in% p, ])
  data.frame(comparison = paste(p, collapse = " vs "), p = ic_test(sub)$p.value)
}))
pairwise$p_holm <- p.adjust(pairwise$p, method = "holm")
pairwise$comparison <- sub("ZT25", "ZT1+24", pairwise$comparison)

cat("\nPairwise interval-censored log-rank tests:\n")
print(data.frame(comparison = pairwise$comparison,
                 p = round(pairwise$p, 4),
                 p_holm = round(pairwise$p_holm, 4)), row.names = FALSE)

## -- Kaplan-Meier bounds used for Figure 2g -----------------------------------
# The figure plots the right-censored Kaplan-Meier curve (event dated at the
# first measurement at or above the endpoint) and shades down to the
# left-censored curve (event dated at the last measurement below it); the band
# between them is the event uncertainty interval.
km_curves <- function(d, bound) {
  time <- if (bound == "upper") ifelse(is.finite(d$right), d$right, d$left) else d$left
  f <- survfit(Surv(time, as.integer(d$event)) ~ d$arm)
  grp <- rep(sub("^d\\$arm=", "", names(f$strata)), f$strata)
  data.frame(bound = bound, arm = grp, day = f$time,
             proportion_below_endpoint = f$surv, n_risk = f$n.risk, n_event = f$n.event)
}
km <- rbind(km_curves(surv_dat, "upper"), km_curves(surv_dat, "lower"))


# =============================================================================
#  Outputs
# =============================================================================
rule("WRITING OUTPUTS")

write.csv(aic_tbl,  "results/mmrm_covariance_selection.csv", row.names = FALSE)
write.csv(wald,     "results/mmrm_joint_wald_tests.csv",     row.names = FALSE)
write.csv(emm,      "results/mmrm_emmeans_by_day.csv",       row.names = FALSE)
write.csv(untr_gm,  "results/untreated_geometric_means.csv", row.names = FALSE)
write.csv(data.frame(test = "Spearman, arm ZT vs log volume at day 18",
                     rho = unname(sp$estimate), p = sp$p.value, n = nrow(d18)),
          "results/spearman_trend_day18.csv", row.names = FALSE)
write.csv(surv_dat, "results/survival_intervals.csv", row.names = FALSE)
write.csv(rbind(
  data.frame(comparison = "Overall (ZT1 vs ZT13 vs ZT1+24)", p = ic$p.value, p_holm = NA_real_),
  pairwise[, c("comparison", "p", "p_holm")]),
  "results/survival_logrank_tests.csv", row.names = FALSE)
write.csv(km, "results/survival_km_bounds.csv", row.names = FALSE)

## -- figures -------------------------------------------------------------------
cols <- c(ZT1 = "#265c9a", ZT13 = "#eb9542", ZT25 = "#e377c2", untreated = "#808080")

# Figure 2f: modelled tumour growth (MMRM estimated marginal means)
pdf("figures/fig2f_mmrm_estimated_marginal_means.pdf", width = 6.5, height = 5)
par(mar = c(4.5, 4.5, 3.5, 1))
plot(NA, xlim = range(emm$day), ylim = range(c(emm$geom_lower, emm$geom_upper)),
     log = "y", xlab = "Days post-inoculation", ylab = expression("Tumour volume (mm"^3*")"),
     main = "")
title("MMRM estimated marginal means", line = 1.8)
for (a in ARMS) {
  e <- emm[emm$arm == a, ]
  polygon(c(e$day, rev(e$day)), c(e$geom_lower, rev(e$geom_upper)),
          col = adjustcolor(cols[a], alpha.f = 0.18), border = NA)
  lines(e$day, e$geom_mean_mm3, col = cols[a], lwd = 2)
}
lines(untr_gm$day, untr_gm$geom_mean_mm3, col = cols["untreated"], lwd = 2, lty = 3)
legend("topleft", c("ZT1", "ZT13", "ZT1+24", "Untreated"), bty = "n",
       col = cols[c("ZT1", "ZT13", "ZT25", "untreated")], lwd = 2, lty = c(1, 1, 1, 3))
mtext(sprintf("Treatment arm: F(%d, %.1f) = %.3f, p = %.4f",
              wald$num_df[1], wald$denom_df[1], wald$F[1], wald$p[1]),
      side = 3, line = 0.4, adj = 1, cex = 0.75)
invisible(dev.off())

# Figure 2g: interval-censored survival
pdf("figures/fig2g_interval_censored_survival.pdf", width = 6.5, height = 5)
par(mar = c(4.5, 4.5, 3.5, 1))
plot(NA, xlim = c(0, max(km$day)), ylim = c(0, 1), xlab = "Days post-inoculation",
     ylab = expression("Proportion below 1000 mm"^3), main = "")
title(expression("Time to 1000 mm"^3), line = 1.8)
grid_x <- seq(0, max(km$day), by = 0.05)   # fine grid so the shading steps cleanly
step_at <- function(d) {
  d <- rbind(data.frame(day = 0, proportion_below_endpoint = 1),
             d[, c("day", "proportion_below_endpoint")])
  approx(d$day, d$proportion_below_endpoint, grid_x, method = "constant", rule = 2)$y
}
for (a in levels(surv_dat$arm)) {
  fu <- step_at(km[km$bound == "upper" & km$arm == a, ])
  fl <- step_at(km[km$bound == "lower" & km$arm == a, ])
  polygon(c(grid_x, rev(grid_x)), c(fu, rev(fl)),
          col = adjustcolor(cols[a], alpha.f = 0.18), border = NA)
  lines(grid_x, fu, col = cols[a], lwd = 2)
}
legend("bottomleft", c("Untreated", "ZT1", "ZT13", "ZT1+24"), bty = "n",
       col = cols[c("untreated", "ZT1", "ZT13", "ZT25")], lwd = 2)
mtext(sprintf("Interval-censored log-rank (treated arms only): p = %.4f", ic$p.value),
      side = 3, line = 0.4, adj = 1, cex = 0.75)
invisible(dev.off())

writeLines(capture.output(sessionInfo()), "results/session_info.txt")

## -- summary of the values quoted in the paper ---------------------------------
rule("VALUES REPORTED IN THE PAPER")
cat(sprintf("Covariance structure selected          : %s\n", best_name))
cat(sprintf("MMRM treatment arm                     : F(%d, %.1f) = %.3f, p = %.4f\n",
            wald$num_df[1], wald$denom_df[1], wald$F[1], wald$p[1]))
cat(sprintf("MMRM treatment arm x day interaction   : F(%d, %.1f) = %.3f, p = %.4f\n",
            wald$num_df[3], wald$denom_df[3], wald$F[3], wald$p[3]))
cat(sprintf("Spearman trend across arms (day 18)    : rho = %.4f, p = %.4f\n",
            sp$estimate, sp$p.value))
cat(sprintf("Interval-censored log-rank (overall)   : p = %.4f\n", ic$p.value))
for (i in seq_len(nrow(pairwise))) {
  cat(sprintf("  %-36s : p = %.4f (Holm %.4f)\n",
              pairwise$comparison[i], pairwise$p[i], pairwise$p_holm[i]))
}
cat("\nResults written to results/ and figures/\n")
