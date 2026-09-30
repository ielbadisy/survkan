#' Predict from a fitted Cox KAN
#'
#' @param object A fitted `kan` object.
#' @param newdata New predictors in the same representation used to fit.
#'   Defaults to the training data.
#' @param type `"risk"` (the log relative hazard \eqn{f(x)}, higher is
#'   riskier), `"link"` (same as `"risk"`), or `"survival"` (matrix of
#'   survival probabilities at `times`, from the Breslow baseline hazard).
#' @param times Time points for `type = "survival"`. Defaults to the
#'   distinct training event times.
#' @param ... Unused.
#' @return A numeric vector (`"risk"`, `"link"`) or an
#'   `nrow(newdata) x length(times)` matrix (`"survival"`).
#' @export
predict.coxkan <- function(object, newdata = NULL, type = c("risk", "link", "survival"),
                        times = NULL, ...) {
  type <- match.arg(type)
  X <- if (is.null(newdata)) object$train$x else kan_apply_blueprint(object$blueprint, newdata)
  lp <- kan_forward_cpp(object$layers, X, object$settings$threads)[, 1]
  if (type != "survival") return(lp)
  base <- object$baseline
  if (is.null(times)) times <- base$time
  idx <- findInterval(times, base$time)
  H0 <- c(0, base$cumhaz)[idx + 1L]
  S <- exp(-outer(exp(lp - base$shift), H0))
  colnames(S) <- format(times)
  S
}
