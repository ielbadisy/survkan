# FP-KAN application: Rotterdam (development) and GBSG (external validation),
# recurrence-free survival, following Royston and Altman (2013).
# Usage: Rscript R/example-res.R    Env: N_BOOT (default 200), N_CORES.
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
here <- if (interactive()) "R" else dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "helpers.R"))
suppressPackageStartupMessages(library(ggplot2))
res_dir <- file.path(here, "..", "results")
fig_dir <- file.path(here, "..", "manuscript", "figures")
dir.create(fig_dir, showWarnings = FALSE)
n_boot <- as.integer(Sys.getenv("N_BOOT", "200"))
cores <- as.integer(Sys.getenv("N_CORES", max(1L, parallel::detectCores() - 1L)))
HORIZON <- 7 * 365.25  # administrative censoring at 84 months

# ---- data ---------------------------------------------------------------------
# Common covariates on a common coding; time in years.
prep <- function(time, status, d, size_mm) {
  keep <- time > 0
  out <- data.frame(
    time = pmin(time, HORIZON) / 365.25, status = as.integer(status == 1 & time <= HORIZON),
    age = d$age, meno = d$meno,
    size2 = as.integer(size_mm > 20 & size_mm <= 50), size3 = as.integer(size_mm > 50),
    grade3 = as.integer(d$grade == 3), nodes = d$nodes, pgr = d$pgr, er = d$er, hormon = d$hormon
  )
  out[keep, ]
}
rot <- subset(survival::rotterdam, nodes > 0)
rfs <- pmax(rot$recur, rot$death)
rfstime <- ifelse(rot$recur == 1, rot$rtime, rot$dtime)
size_mm <- c(`<=20` = 10, `20-50` = 35, `>50` = 60)[as.character(rot$size)]
dev <- prep(rfstime, rfs, rot, size_mm)
gb <- survival::gbsg
val <- prep(gb$rfstime, gb$status, gb, gb$size)
vars <- c("age", "meno", "size2", "size3", "grade3", "nodes", "pgr", "er", "hormon")
cat(sprintf("Development: n = %d, events = %d; validation: n = %d, events = %d\n",
            nrow(dev), sum(dev$status), nrow(val), sum(val$status)))

# ---- models -----------------------------------------------------------------------
fml <- surv_formula(vars)
# Expert model: the fractional-polynomial transformations of Sauerbrei and Royston.
expert <- function(d) transform(d, enodes = exp(-0.12 * nodes), lpgr = log(pgr + 1))
fml_expert <- surv_formula(c(setdiff(vars, c("nodes", "pgr")), "enodes", "lpgr"))
cont <- c("age", "nodes", "pgr", "er")
fits <- list(
  rp_ph = rpsurv(fml, dev, df = 3),
  rp_tve = rpsurv(fml, dev, df = 3, tve = vars, tve.df = 2),
  rp_expert = rpsurv(fml_expert, expert(dev), df = 3),
  fpkan = fpkan(fml, dev, seed = 2026),
  fpkan_ad2 = fpkan(fml, dev, tve.adaptive = 2, seed = 2026)
)
predS <- function(m, newdata, times) {
  f <- fits[[m]]
  if (inherits(f, "fpkan")) return(unname(as.matrix(predict(f, newdata, times = times))))
  if (m == "rp_expert") newdata <- expert(newdata)
  rp_pred(f, newdata, times)
}

# ---- external validation in GBSG ------------------------------------------------------
times <- seq(1, 5, by = 0.25)
t5 <- which(times == 5)
km <- survfit(Surv(time, status) ~ 1, val)
perf <- do.call(rbind, lapply(names(fits), function(m) {
  S <- predS(m, val, times)
  risk <- 1 - S[, t5]
  # Calibration at 5 years: observed KM risk against mean predicted risk by quintile.
  g <- cut(risk, stats::quantile(risk, 0:5 / 5), include.lowest = TRUE, labels = FALSE)
  obs <- vapply(1:5, function(k) {
    s <- summary(survfit(Surv(time, status) ~ 1, val[g == k, ]), times = 5, extend = TRUE)$surv
    1 - s
  }, numeric(1))
  pr <- tapply(risk, g, mean)
  lp <- log(-log(pmin(pmax(S[, t5], 1e-10), 1 - 1e-10)))
  slope <- unname(coef(coxph(Surv(time, status) ~ lp, val)))
  data.frame(model = m, cindex = harrell_c(val$time, val$status, risk),
             ibs = ibs(val$time, val$status, S, times),
             oe = (1 - summary(km, times = 5)$surv) / mean(risk), cal_slope = slope,
             cal_group = I(list(data.frame(pred = as.vector(pr), obs = obs))))
}))
print(perf[, c("model", "cindex", "ibs", "oe", "cal_slope")], digits = 3)
write.csv(perf[, c("model", "cindex", "ibs", "oe", "cal_slope")],
          file.path(res_dir, "tab-application.csv"), row.names = FALSE)

# ---- effects: bootstrap AME(t) and the nodes surface ------------------------------------
bt <- bootfpkan(fits$fpkan_ad2, B = n_boot, seed = 2026, cores = cores)
eff_times <- seq(0.5, 7, by = 0.25)
ame <- do.call(rbind, lapply(cont, function(v) {
  cbind(feature = v, kaneffect(bt, v, times = eff_times, type = "ame", interval = "confidence"))
}))
write.csv(ame, file.path(res_dir, "tab-application-ame.csv"), row.names = FALSE)
surf <- kaneffect(bt, "nodes", times = c(1, 3, 5), values = 1:20, type = "surface",
                  interval = "confidence")
write.csv(surf, file.path(res_dir, "tab-application-nodes.csv"), row.names = FALSE)
saveRDS(list(fits = fits, boot = bt, perf = perf, ame = ame, surf = surf),
        file.path(res_dir, "application.rds"))

# ---- figures ------------------------------------------------------------------------------
theme_paper <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25),
        strip.text = element_text(face = "bold"))
units <- c(age = "per year", nodes = "per node", pgr = "per fmol/l", er = "per fmol/l")
ame$panel <- factor(paste(ame$feature, units[ame$feature]), paste(cont, units[cont]))
g1 <- ggplot(ame, aes(time, ame)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#2a78d6", alpha = 0.2) +
  geom_line(colour = "#2a78d6", linewidth = 0.7) +
  facet_wrap(~ panel, nrow = 1, scales = "free_y") +
  labs(x = "Years since surgery", y = expression(AME[j](t) ~ "(log cumulative hazard)")) +
  theme_paper
surf$when <- factor(paste0("t = ", surf$time, " y"), paste0("t = ", c(1, 3, 5), " y"))
pal3 <- c("t = 1 y" = "#2a78d6", "t = 3 y" = "#eb6834", "t = 5 y" = "#1baf7a")
g2 <- ggplot(surf, aes(value, effect, colour = when, fill = when)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = pal3, name = NULL) + scale_fill_manual(values = pal3, name = NULL) +
  labs(x = "Positive lymph nodes", y = "Partial dependence vs median") +
  theme_paper + theme(legend.position = "bottom")
cal <- do.call(rbind, lapply(seq_len(nrow(perf)), function(i) cbind(model = perf$model[i], perf$cal_group[[i]])))
cal$model <- factor(cal$model, names(fits))
g3 <- ggplot(cal, aes(pred, obs)) +
  geom_abline(colour = "grey50", linetype = "dashed", linewidth = 0.3) +
  geom_line(colour = "grey40", linewidth = 0.4) + geom_point(size = 1.8, colour = "#2a78d6") +
  facet_wrap(~ model, nrow = 1) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = "Mean predicted 5-year risk", y = "Observed (Kaplan-Meier)") + theme_paper
ggsave(file.path(fig_dir, "fig-app-ame.pdf"), g1, width = 7.2, height = 2.4)
ggsave(file.path(fig_dir, "fig-app-nodes.pdf"), g2, width = 3.6, height = 3)
ggsave(file.path(fig_dir, "fig-app-calibration.pdf"), g3, width = 7.2, height = 2.2)
cat("Application results in", res_dir, "; figures in", fig_dir, "\n")
