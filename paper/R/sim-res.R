# FP-KAN simulation study, results step: performance tables (with Monte Carlo
# standard errors) and figures from results/simA*.rds and results/simB*.rds.
# Usage: Rscript R/sim-res.R   (TAG env var selects result files, as in sim-run.R)
suppressPackageStartupMessages({
  library(mcstatsim)
  library(ggplot2)
})
here <- if (interactive()) "R" else dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
res_dir <- file.path(here, "..", "results")
fig_dir <- file.path(here, "..", "manuscript", "figures")
dir.create(fig_dir, showWarnings = FALSE)
tag <- Sys.getenv("TAG", "")

# Performance helpers returning an estimate and its Monte Carlo SE, named `nm` and `nm_mcse`.
nmd <- function(est, se, nm) setNames(list(est, se), c(nm, paste0(nm, "_mcse")))
mc_mean <- function(x, nm = "mean") nmd(mean(x), stats::sd(x) / sqrt(length(x)), nm)
mc_rate <- function(z, nm = "rate") nmd(mean(z), sqrt(mean(z) * (1 - mean(z)) / length(z)), nm)
emp_se <- function(x, nm = "empse") nmd(stats::sd(x), stats::sd(x) / sqrt(2 * (length(x) - 1)), nm)

models <- c("cox", "rp_ph", "rp_tve", "rp_rcs", "rp_rcs_tve", "coxkan", "fpkan", "fpkan_ad2", "fpkan_h5")
tve_models <- c("rp_tve", "rp_rcs_tve", "fpkan", "fpkan_ad2", "fpkan_h5")
scen_order <- c("ph_linear", "tve_linear", "nle_ph", "nle_tve", "inter_tve")
TVE_THRESHOLD <- 0.25  # range of AME_j(t) over t in [1, 8] on the log cumulative hazard scale

# ---- arm A: prediction -------------------------------------------------------
A <- readRDS(file.path(res_dir, paste0("simA", tag, ".rds")))
cat("Censoring:", format(round(range(A$est[A$measure == "cens_rate"]), 3)), "\n")
pred <- do.call(rbind, lapply(c("mise", "cindex", "ibs", "sec"), function(ms) {
  s <- summarise_sim(A[A$measure == ms, ], digits = NULL, by = c("scenario", "n", "model"),
                     measures = list(m = ~ mc_mean(est)))
  cbind(measure = ms, s)
}))
pred$model <- factor(pred$model, models)
pred$scenario <- factor(pred$scenario, scen_order)
pred <- pred[order(pred$measure, pred$scenario, pred$n, pred$model), ]
write.csv(pred, file.path(res_dir, paste0("tab-prediction", tag, ".csv")), row.names = FALSE)

# Wide table for the manuscript: mean (MCSE), MISE x 1000.
wide <- function(ms, scale = 1, digits = 3) {
  d <- pred[pred$measure == ms, ]
  d$cell <- sprintf(paste0("%.", digits, "f (%.", digits, "f)"), scale * d$mean, scale * d$mean_mcse)
  w <- reshape(d[, c("scenario", "n", "model", "cell")], idvar = c("scenario", "n"),
               timevar = "model", direction = "wide")
  names(w) <- sub("^cell\\.", "", names(w))
  w[order(w$scenario, w$n), ]
}
write.csv(wide("mise", 1000, 2), file.path(res_dir, paste0("tab-mise-wide", tag, ".csv")), row.names = FALSE)
write.csv(wide("cindex"), file.path(res_dir, paste0("tab-cindex-wide", tag, ".csv")), row.names = FALSE)
write.csv(wide("ibs"), file.path(res_dir, paste0("tab-ibs-wide", tag, ".csv")), row.names = FALSE)

# Worst-case regret over the 10 scenario x n cells: MISE and IBS as a ratio to the
# best method in the cell, C-index as the gap to the best.
regret <- do.call(rbind, lapply(c("mise", "ibs", "cindex"), function(ms) {
  d <- pred[pred$measure == ms, ]
  best <- ave(d$mean, d$scenario, d$n, FUN = if (ms == "cindex") max else min)
  d$r <- if (ms == "cindex") best - d$mean else d$mean / best
  do.call(rbind, lapply(list(all = c(500, 2000), n500 = 500, n2000 = 2000), function(nn) {
    s <- d[d$n %in% nn, ]
    data.frame(measure = ms, n = paste(nn, collapse = "+"), model = levels(s$model),
               worst = as.numeric(tapply(s$r, s$model, max)),
               median = as.numeric(tapply(s$r, s$model, stats::median)))
  }))
}))
write.csv(regret, file.path(res_dir, paste0("tab-regret", tag, ".csv")), row.names = FALSE)
cens <- aggregate(est ~ scenario, A[A$measure == "cens_rate", ], mean)
print(cens, digits = 3)

# ---- arm A: AME bias, empirical SE, RMSE -------------------------------------
ame <- A[A$measure == "ame", ]
ame$err <- ame$est - ame$truth
ame_tab <- summarise_sim(ame, digits = NULL, by = c("scenario", "n", "model", "var", "time"),
                         measures = list(bias = ~ mc_mean(err, "bias"), se = ~ emp_se(est),
                                         rmse = ~ calc_rmse(err, 0)))
write.csv(ame_tab, file.path(res_dir, paste0("tab-ame", tag, ".csv")), row.names = FALSE)

# ---- arm A: detection of time-varying effects ---------------------------------
rng <- A[A$measure == "tve_range" & A$model %in% tve_models, ]
rng$role <- ifelse(rng$truth > TVE_THRESHOLD, "true TVE (x2)",
                   ifelse(rng$var %in% c("x4", "x5", "x6"), "noise", "proportional signal"))
rng$detect <- as.numeric(rng$est > TVE_THRESHOLD)
det <- summarise_sim(rng, digits = NULL, by = c("scenario", "n", "model", "role"),
                     measures = list(d = ~ mc_rate(detect)))
det$rule <- "range > 0.25"

# RP comparators also get their conventional rule: Wald test of the covariate's
# time-varying terms at the 5% level.
wd <- A[A$measure == "tve_wald_p", ]
if (nrow(wd)) {
  wd <- merge(wd[, c("scenario", "n", "model", "var", "est")],
              unique(rng[, c("scenario", "n", "var", "role")]))
  wd$detect <- as.numeric(wd$est < 0.05)
  dw <- summarise_sim(wd, digits = NULL, by = c("scenario", "n", "model", "role"),
                      measures = list(d = ~ mc_rate(detect)))
  dw$rule <- "Wald p < 0.05"
  det <- rbind(det, dw)
}
write.csv(det, file.path(res_dir, paste0("tab-tve-detection", tag, ".csv")), row.names = FALSE)

# ---- arm A: calibration at the 25/50/75% event-time quantiles -------------------
cal <- A[A$measure %in% c("cal_slope", "ici") & is.finite(A$est), ]
if (nrow(cal)) {
  ct <- do.call(rbind, lapply(c("cal_slope", "ici"), function(ms) {
    s <- summarise_sim(cal[cal$measure == ms, ], digits = NULL,
                       by = c("scenario", "n", "model", "time"),
                       measures = list(m = ~ mc_mean(est)))
    cbind(measure = ms, s)
  }))
  write.csv(ct, file.path(res_dir, paste0("tab-calibration", tag, ".csv")), row.names = FALSE)
}

# ---- arm B: bootstrap coverage -------------------------------------------------
Bf <- file.path(res_dir, paste0("simB", tag, ".rds"))
if (file.exists(Bf)) {
  B <- readRDS(Bf)
  B$var[is.na(B$var)] <- "none"  # surv0 has no covariate; NA groups would be dropped
  cov <- summarise_sim(B, digits = NULL, by = c("scenario", "n", "model", "measure", "var", "time"),
                       measures = list(cov = ~ calc_coverage(lower, upper, truth),
                                       width = ~ mc_mean(upper - lower, "width"),
                                       bias = ~ mc_mean(est - truth, "bias")))
  write.csv(cov, file.path(res_dir, paste0("tab-coverage", tag, ".csv")), row.names = FALSE)
}

# ---- figures ---------------------------------------------------------------------
# Palette: validated categorical slots 1-4 (blue, orange, aqua, yellow), light mode.
pal <- c(rp_tve = "#2a78d6", rp_rcs_tve = "#eb6834", fpkan = "#1baf7a", fpkan_ad2 = "#eda100")
theme_paper <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25),
        legend.position = "bottom", strip.text = element_text(face = "bold"))

# Figure: MISE by method (dot + 2 MCSE), one panel per scenario, log scale.
d <- pred[pred$measure == "mise", ]
d$n <- factor(d$n)
g1 <- ggplot(d, aes(x = 1000 * mean, y = model, shape = n)) +
  geom_errorbar(aes(xmin = 1000 * pmax(mean - 2 * mean_mcse, mean / 10), xmax = 1000 * (mean + 2 * mean_mcse)),
                width = 0, orientation = "y", linewidth = 0.4, colour = "grey40") +
  geom_point(size = 2.2, colour = "grey15") +
  scale_x_log10() + scale_y_discrete(limits = rev(models)) +
  scale_shape_manual(values = c(`500` = 1, `2000` = 16), name = "Training size") +
  facet_wrap(~ scenario, nrow = 1) +
  labs(x = expression("MISE of " * S(t ~ "|" ~ x) %*% 10^3 * " (log scale)"), y = NULL) +
  theme_paper
ggsave(file.path(fig_dir, paste0("fig-mise", tag, ".pdf")), g1, width = 7.2, height = 3.2)

# Figure: mean estimated AME_x2(t) and AME_x1(t) against the truth, TVE models.
a <- ame_tab[ame_tab$model %in% names(pal) & ame_tab$var %in% c("x1", "x2") &
               ame_tab$scenario %in% c("tve_linear", "nle_tve", "inter_tve"), ]
tr <- aggregate(truth ~ scenario + n + var + time, ame, mean)
a <- merge(a, tr)
a$est <- a$truth + a$bias
a <- a[order(match(a$scenario, scen_order), a$n), ]
a$panel <- factor(paste0(a$scenario, ", n = ", a$n), unique(paste0(a$scenario, ", n = ", a$n)))
a$var <- factor(a$var, c("x2", "x1"), c("AME[x2](t)", "AME[x1](t)"))
g2 <- ggplot(a, aes(time, est, colour = model)) +
  geom_line(aes(y = truth), colour = "grey20", linetype = "dashed", linewidth = 0.5) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.4) +
  scale_colour_manual(values = pal, name = NULL) +
  scale_x_log10(breaks = c(1, 2, 4, 8)) +
  facet_grid(var ~ panel, scales = "free_y", labeller = labeller(var = label_parsed)) +
  labs(x = "Time (log scale)", y = "Mean estimate (dashed: truth)") +
  theme_paper
ggsave(file.path(fig_dir, paste0("fig-ame", tag, ".pdf")), g2, width = 7.2, height = 3.8)
cat("Tables in", res_dir, "; figures in", fig_dir, "\n")
