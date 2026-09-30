# Evaluates `expr` under a fixed seed without disturbing the caller's RNG
# stream.
kan_with_seed <- function(seed, expr) {
  env <- globalenv()
  had <- exists(".Random.seed", envir = env, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = env, inherits = FALSE)
  on.exit({
    if (had) assign(".Random.seed", old, envir = env)
    else if (exists(".Random.seed", envir = env, inherits = FALSE)) rm(".Random.seed", envir = env)
  })
  set.seed(seed)
  expr
}

kan_task_code <- function(task) {
  switch(task, regression = 0L, binary = 1L, multiclass = 2L, survival = 3L)
}

# Harrell's concordance index for a risk score (higher = riskier).
kan_cindex <- function(time, event, risk) {
  n <- length(time)
  ord <- order(time)
  time <- time[ord]
  event <- event[ord]
  risk <- risk[ord]
  conc <- 0
  total <- 0
  for (i in seq_len(n)) {
    if (event[i] != 1) next
    later <- which(time > time[i])
    if (length(later) == 0L) next
    total <- total + length(later)
    conc <- conc + sum(risk[i] > risk[later]) + 0.5 * sum(risk[i] == risk[later])
  }
  if (total == 0) return(NA_real_)
  conc / total
}

# Breslow estimate of the baseline cumulative hazard at the distinct event
# times, given training risk scores.
kan_breslow <- function(time, event, lp) {
  ord <- order(time)
  time <- time[ord]
  event <- event[ord]
  risk <- exp(lp[ord] - max(lp))
  event_times <- sort(unique(time[event == 1]))
  increments <- vapply(event_times, function(t) {
    sum(event[time == t]) / sum(risk[time >= t])
  }, numeric(1))
  list(time = event_times, cumhaz = cumsum(increments), shift = max(lp))
}
