# Coerces a survival outcome (a `survival::Surv` object, or a two-column
# matrix/data.frame of (time, event)) into a plain two-column numeric
# matrix. Avoids a hard dependency on the 'survival' package.
kan_as_time_event <- function(y) {
  if (inherits(y, "Surv")) {
    m <- unclass(y)
    return(matrix(as.numeric(m[, 1:2]), ncol = 2, dimnames = list(NULL, c("time", "event"))))
  }
  if (is.matrix(y) || is.data.frame(y)) {
    if (ncol(y) != 2L) {
      stop("Survival `y` must have exactly two columns: time and event.", call. = FALSE)
    }
    m <- as.matrix(y)
    storage.mode(m) <- "double"
    colnames(m) <- c("time", "event")
    return(m)
  }
  stop("`task = \"survival\"` requires `y` to be a `survival::Surv()` object or a two-column (time, event) matrix/data.frame.", call. = FALSE)
}

kan_n_obs <- function(y) {
  if (inherits(y, "Surv") || is.matrix(y) || is.data.frame(y)) nrow(y) else length(y)
}

kan_index_outcome <- function(y, index) {
  if (inherits(y, "Surv") || is.matrix(y) || is.data.frame(y)) y[index, , drop = FALSE] else y[index]
}

# Learns how to turn a predictor data.frame into the numeric design matrix
# the network sees: numeric columns are median-imputed and standardized,
# categorical columns are one-hot encoded.
kan_train_blueprint <- function(x) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (is.null(names(x)) || any(names(x) == "")) names(x) <- paste0("x", seq_len(ncol(x)))
  for (nm in names(x)) {
    if (is.character(x[[nm]])) x[[nm]] <- factor(x[[nm]])
    if (is.logical(x[[nm]])) x[[nm]] <- factor(x[[nm]], levels = c(FALSE, TRUE))
  }
  types <- vapply(x, function(col) if (is.numeric(col)) "numeric" else "categorical", character(1))
  numeric_info <- list()
  categorical_info <- list()
  columns <- character()
  source <- character()
  for (nm in names(x)) {
    if (types[[nm]] == "numeric") {
      values <- x[[nm]]
      impute <- stats::median(values, na.rm = TRUE)
      if (!is.finite(impute)) impute <- 0
      values[is.na(values)] <- impute
      scale <- stats::sd(values)
      if (!is.finite(scale) || scale == 0) scale <- 1
      numeric_info[[nm]] <- list(impute = impute, center = mean(values), scale = scale)
      columns <- c(columns, nm)
      source <- c(source, nm)
    } else {
      lev <- levels(droplevels(factor(x[[nm]])))
      categorical_info[[nm]] <- list(levels = lev)
      columns <- c(columns, paste0(nm, lev))
      source <- c(source, rep(nm, length(lev)))
    }
  }
  list(feature_names = names(x), types = types, numeric = numeric_info,
       categorical = categorical_info, columns = columns, source = source)
}

kan_apply_blueprint <- function(blueprint, new_data) {
  new_data <- as.data.frame(new_data, stringsAsFactors = FALSE)
  if (is.null(names(new_data)) || any(names(new_data) == "")) {
    if (ncol(new_data) == length(blueprint$feature_names)) names(new_data) <- blueprint$feature_names
  }
  missing_cols <- setdiff(blueprint$feature_names, names(new_data))
  if (length(missing_cols) > 0L) {
    stop(sprintf("Missing predictors in `newdata`: %s.", paste(missing_cols, collapse = ", ")), call. = FALSE)
  }
  n <- nrow(new_data)
  blocks <- vector("list", length(blueprint$feature_names))
  for (a in seq_along(blueprint$feature_names)) {
    nm <- blueprint$feature_names[a]
    if (identical(blueprint$types[[nm]], "numeric")) {
      info <- blueprint$numeric[[nm]]
      values <- as.numeric(new_data[[nm]])
      values[is.na(values)] <- info$impute
      blocks[[a]] <- matrix((values - info$center) / info$scale, nrow = n, ncol = 1L)
    } else {
      lev <- blueprint$categorical[[nm]]$levels
      values <- as.character(new_data[[nm]])
      values[is.na(values) | !values %in% lev] <- lev[1]
      onehot <- matrix(0, nrow = n, ncol = length(lev))
      onehot[cbind(seq_len(n), match(values, lev))] <- 1
      blocks[[a]] <- onehot
    }
  }
  mm <- do.call(cbind, blocks)
  dimnames(mm) <- list(NULL, blueprint$columns)
  mm
}

# Maps a design-matrix column back to the original predictor scale (used for
# plot axes). Returns the identity for one-hot columns.
kan_unscale_column <- function(blueprint, column, values) {
  nm <- blueprint$source[column]
  if (identical(blueprint$types[[nm]], "numeric")) {
    info <- blueprint$numeric[[nm]]
    return(values * info$scale + info$center)
  }
  values
}
