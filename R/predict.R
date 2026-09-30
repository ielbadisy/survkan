#' Predict from a fitted KAN
#'
#' @param object A fitted `kan` object.
#' @param newdata New predictors in the same representation used to fit.
#'   Defaults to the training data.
#' @param type `"response"` (regression: prediction on the outcome scale;
#'   binary: probability of the second level; survival: risk score, higher
#'   is riskier), `"class"` (classification: predicted label), `"prob"`
#'   (classification: matrix of class probabilities), `"link"` (raw network
#'   output), or `"survival"` (survival: matrix of survival probabilities
#'   at `times`, from a Breslow baseline hazard).
#' @param times Time points for `type = "survival"`. Defaults to the
#'   distinct training event times.
#' @param ... Unused.
#' @return A numeric vector, a factor, or a matrix, depending on `type`.
#' @export
predict.kan <- function(object, newdata = NULL,
                        type = c("response", "class", "prob", "link", "survival"),
                        times = NULL, ...) {
  type <- match.arg(type)
  X <- if (is.null(newdata)) object$train$x else kan_apply_blueprint(object$blueprint, newdata)
  out <- kan_forward_cpp(object$layers, X, object$settings$threads)
  if (type == "link") return(if (ncol(out) == 1L) out[, 1] else out)
  task <- object$task
  if (task == "regression") {
    if (type != "response") stop("Only `type = \"response\"` or \"link\" apply to regression.", call. = FALSE)
    return(out[, 1] * object$y_scale + object$y_center)
  }
  if (task == "survival") {
    lp <- out[, 1]
    if (type == "response") return(lp)
    if (type != "survival") stop("Use `type = \"response\"`, \"link\" or \"survival\" for survival.", call. = FALSE)
    base <- object$baseline
    if (is.null(times)) times <- base$time
    idx <- findInterval(times, base$time)
    H0 <- c(0, base$cumhaz)[idx + 1L]
    S <- exp(-outer(exp(lp - base$shift), H0))
    colnames(S) <- format(times)
    return(S)
  }
  if (type == "survival") stop("`type = \"survival\"` needs a survival fit.", call. = FALSE)
  if (task == "binary") {
    p1 <- 1 / (1 + exp(-out[, 1]))
    if (type == "response") return(p1)
    if (type == "prob") {
      P <- cbind(1 - p1, p1)
      colnames(P) <- object$levels
      return(P)
    }
    return(factor(object$levels[ifelse(p1 >= 0.5, 2L, 1L)], levels = object$levels))
  }
  E <- exp(out - apply(out, 1, max))
  P <- E / rowSums(E)
  colnames(P) <- object$levels
  if (type == "prob") return(P)
  if (type == "response") stop("Use `type = \"class\"` or \"prob\" for multiclass.", call. = FALSE)
  factor(object$levels[max.col(P, ties.method = "first")], levels = object$levels)
}
