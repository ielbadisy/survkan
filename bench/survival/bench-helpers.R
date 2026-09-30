# Shared helpers for the survival benchmark: Cox PH vs densemlp vs kan.
library(survival)

# ---- data -------------------------------------------------------------------

sim_surv <- function(n, scenario, p = 10) {
  X <- matrix(runif(n * p, -1, 1), n, dimnames = list(NULL, paste0("x", seq_len(p))))
  x1 <- X[, 1]; x2 <- X[, 2]; x3 <- X[, 3]
  lp <- switch(scenario,
    linear      = 0.8 * x1 - 0.6 * x2 + 0.4 * x3,
    nonlinear   = sin(pi * x1) + 1.5 * x2^2 + 0.5 * x3,
    interaction = x1 + x2 + 1.5 * x1 * x2 + (x3 > 0)
  )
  t_event <- (-log(runif(n)) / (0.1 * exp(lp)))^(1 / 1.5)  # Weibull baseline
  t_cens <- runif(n, 0, quantile(t_event, 0.95))
  list(X = X, time = pmin(t_event, t_cens), status = as.integer(t_event <= t_cens), lp = lp)
}

real_surv <- function(name) {
  d <- switch(name,
    lung = transform(na.omit(subset(survival::lung, select = -inst)), status = status - 1L),
    veteran = survival::veteran,
    pbc = {
      x <- subset(survival::pbc[1:312, ], select = -id)
      x$status <- as.integer(x$status == 2)
      na.omit(x)
    },
    gbsg = subset(survival::gbsg, select = -pid),
    rotterdam = {
      x <- subset(survival::rotterdam, select = -c(pid, rtime, recur))
      names(x)[names(x) == "dtime"] <- "time"
      names(x)[names(x) == "death"] <- "status"
      x
    },
    colon = {
      x <- subset(survival::colon, etype == 2, select = -c(id, study, etype))
      na.omit(x)
    },
    flchain = {
      x <- subset(survival::flchain, select = -chapter)
      names(x)[names(x) == "futime"] <- "time"
      names(x)[names(x) == "death"] <- "status"
      x <- x[x$time > 0, ]
      na.omit(x)
    }
  )
  if (name == "gbsg") names(d)[names(d) == "rfstime"] <- "time"
  X <- model.matrix(~ . - 1, subset(d, select = -c(time, status)))
  X <- X[, apply(X, 2, function(v) length(unique(v)) > 1), drop = FALSE]
  list(X = X, time = as.numeric(d$time), status = as.integer(d$status))
}

# ---- metrics ----------------------------------------------------------------

harrell_c <- function(time, status, risk) {
  survival::concordance(Surv(time, status) ~ risk, reverse = TRUE)$concordance
}

breslow_surv <- function(time, status, lp_train, lp_test, times) {
  ord <- order(time)
  time <- time[ord]; status <- status[ord]
  shift <- max(lp_train)
  risk <- exp(lp_train[ord] - shift)
  ev <- sort(unique(time[status == 1]))
  inc <- vapply(ev, function(t) sum(status[time == t]) / sum(risk[time >= t]), numeric(1))
  H0 <- stepfun(ev, c(0, cumsum(inc)))(times)
  exp(-outer(exp(lp_test - shift), H0))
}

# IPCW integrated Brier score (Graf et al. 1999) over `times`.
ibs <- function(time, status, S, times) {
  km_c <- survfit(Surv(time, 1 - status) ~ 1)
  G <- stepfun(km_c$time, c(1, km_c$surv))
  G_t <- pmax(G(times), 1e-8)
  G_i <- pmax(G(time - 1e-10), 1e-8)
  bs <- vapply(seq_along(times), function(j) {
    t <- times[j]
    died <- time <= t & status == 1
    alive <- time > t
    mean(died * S[, j]^2 / G_i + alive * (1 - S[, j])^2 / G_t[j])
  }, numeric(1))
  sum(diff(times) * (head(bs, -1) + tail(bs, -1)) / 2) / diff(range(times))
}

# ---- models -----------------------------------------------------------------

fit_models <- function(Xtr, ttr, str, Xte, seed) {
  sc <- scale(Xtr)
  ctr <- attr(sc, "scaled:center"); sds <- attr(sc, "scaled:scale")
  Xte_s <- scale(Xte, ctr, sds)
  y <- Surv(ttr, str)
  out <- list()

  t0 <- proc.time()[["elapsed"]]
  cx <- coxph(y ~ ., data = data.frame(sc), ties = "breslow")
  out$cox <- list(
    lp_tr = as.numeric(sc %*% ifelse(is.na(coef(cx)), 0, coef(cx))),
    lp_te = as.numeric(Xte_s %*% ifelse(is.na(coef(cx)), 0, coef(cx))),
    time = proc.time()[["elapsed"]] - t0
  )

  t0 <- proc.time()[["elapsed"]]
  dm <- densemlp::densemlp(sc, y, task = "survival", hidden_units = c(32, 16),
                           epochs = 200L, batch_size = 128L, lr = 1e-3,
                           validation = 0.2, patience = 20L, seed = seed, ncores = 1L)
  out$densemlp <- list(
    lp_tr = as.numeric(predict(dm, sc)),
    lp_te = as.numeric(predict(dm, Xte_s)),
    time = proc.time()[["elapsed"]] - t0
  )

  t0 <- proc.time()[["elapsed"]]
  km <- survkan::coxkan(sc, y, hidden = 5, grid = 5, epochs = 200, batch_size = 128,
                 lr = 0.01, validation = 0.2, patience = 20, seed = seed, threads = 1)
  out$kan <- list(
    lp_tr = as.numeric(predict(km, sc)),
    lp_te = as.numeric(predict(km, Xte_s)),
    time = proc.time()[["elapsed"]] - t0
  )
  out
}

evaluate <- function(fits, ttr, str, tte, ste) {
  times <- seq(quantile(tte, 0.1), quantile(tte, 0.8), length.out = 50)
  do.call(rbind, lapply(names(fits), function(m) {
    f <- fits[[m]]
    S <- breslow_surv(ttr, str, f$lp_tr, f$lp_te, times)
    data.frame(model = m, cindex = harrell_c(tte, ste, f$lp_te),
               ibs = ibs(tte, ste, S, times), fit_time = f$time)
  }))
}
