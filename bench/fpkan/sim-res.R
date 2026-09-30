# FP-KAN benchmark, results step: mean (SE) per setting and model.
here <- if (interactive()) "." else dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
agg <- function(res, by) {
  res <- as.data.frame(res)
  keys <- c(by, "model")
  out <- do.call(rbind, lapply(split(res, res[keys], drop = TRUE), function(d) {
    m <- function(v) mean(v, na.rm = TRUE)
    se <- function(v) stats::sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v)))
    cbind(d[1, keys, drop = FALSE], reps = nrow(d),
          cindex = m(d$cindex), cindex_se = se(d$cindex),
          ibs = m(d$ibs), ibs_se = se(d$ibs),
          mise = m(d$mise), mise_se = se(d$mise), sec = m(d$sec))
  }))
  out[do.call(order, out[keys]), ]
}
for (f in c("sim", "real")) {
  path <- file.path(here, "results", paste0(f, ".rds"))
  if (!file.exists(path)) next
  s <- agg(readRDS(path), if (f == "sim") c("scenario", "n") else "dataset")
  num <- vapply(s, is.numeric, logical(1))
  s[num] <- lapply(s[num], signif, 4)
  write.csv(s, file.path(here, paste0("summary-", f, ".csv")), row.names = FALSE)
}
