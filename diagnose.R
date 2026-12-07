# Pairwise diagnosability of quantitative traits (Isler et al. 1998)
# Rafael D. Lima | December 2026

# Arguments:
#   data: data frame with one row per independent sample.
#   group: name of the population or taxon column (first column by default).
#   vars: character vector of numeric trait column names (all other columns by default).
#   min.sample: minimum number of finite measurements per group and trait (at least 2).
# Returns a data frame with one row per unordered group pair and trait.
# TRUE = criterion met; FALSE = criterion not met; NA = insufficient data.

diagnose <- function(data, group = names(data)[1L], vars = setdiff(names(data), group), min.sample = 2L) {
  # Validate inputs to avoid silently analyzing metadata or misassigned samples.
  if (!is.data.frame(data) || ncol(data) < 2L || anyDuplicated(names(data))) {
    stop("'data' must be a data frame with at least two uniquely named columns.")
  }
  if (!is.character(group) || length(group) != 1L || is.na(group) || !group %in% names(data)) {
    stop("'group' must be the name of a column in 'data'.")
  }
  if (!is.character(vars) || !length(vars) || anyNA(vars) || anyDuplicated(vars) ||
      !all(vars %in% names(data)) || group %in% vars) {
    stop("'vars' must contain unique trait column names, excluding the group column.")
  }
  numeric.traits <- vapply(data[vars], function(x) is.numeric(x) || (is.logical(x) && all(is.na(x))), logical(1))
  if (!all(numeric.traits)) {
    stop("Non-numeric trait columns: ", paste(vars[!numeric.traits], collapse = ", "))
  }
  if (!is.numeric(min.sample) || length(min.sample) != 1L || !is.finite(min.sample) ||
      min.sample < 2 || min.sample != floor(min.sample)) {
    stop("'min.sample' must be an integer >= 2.")
  }

  # Preserve factor-level order, if specified; otherwise sort group names.
  g <- data[[group]]
  if (!is.atomic(g) || !is.null(dim(g)) || anyNA(g) || any(!nzchar(trimws(as.character(g))))) {
    stop("Group labels must be nonmissing and nonblank.")
  }
  pops <- if (is.factor(g)) levels(droplevels(g)) else sort(unique(as.character(g)))
  if (length(pops) < 2L) {
    stop("At least two observed groups are required.")
  }
  g <- as.character(g)
  pairs <- combn(pops, 2, simplify = FALSE)

  # Evaluate both criteria for every group pair and trait.
  results <- lapply(pairs, function(pair) {
    do.call(rbind, lapply(vars, function(v) {
      x <- data[[v]][g == pair[1]]
      y <- data[[v]][g == pair[2]]
      # Omit missing/nonfinite measurements within each trait.
      x <- x[is.finite(x)]; y <- y[is.finite(y)]
      n1 <- length(x); n2 <- length(y)
      raw <- bounds <- NA

      if (min(n1, n2) >= min.sample) {
        # Orient by trait mean, retaining the original group labels and sample sizes.
        if (mean(x) > mean(y)) {
          tmp <- x; x <- y; y <- tmp
        }
        # Criterion 1: observed ranges must be strictly nonoverlapping.
        raw <- max(x) < min(y)

        # Criterion 2: mean +/- t * SD limits must not overlap beyond a shared endpoint.
        # Use the 97.5th percentile of Student's t with each group's own n - 1 df.
        bounds <- mean(x) + qt(0.975, df = length(x) - 1L)*sd(x) <=
                  mean(y) - qt(0.975, df = length(y) - 1L)*sd(y)
      }

      data.frame(pop1 = pair[1], pop2 = pair[2], variable = v, n1 = n1, n2 = n2,
                 raw.nonoverlap = raw, t.nonoverlap = bounds, diagnostic = raw & bounds,
                 stringsAsFactors = FALSE)
    }))
  })
  results <- do.call(rbind, results)
  rownames(results) <- NULL
  results
}
