#' Fit and apply fixed median-of-ratios normalization
#'
#' Fits a geometric mean for each gene with positive counts in every reference
#' sample. Each new sample is divided by its own median-of-ratios size factor,
#' computed in log space using positive counts for genes shared with the
#' reference. No scaling across the new samples is performed.
#'
#' @param x Gene-by-sample table of untransformed expected counts.
#' @param reference Result of [rsem_fit_normalization()].
#' @return The fit returns an `rsem_normalization` object. The apply function
#'   returns a data frame with the original rows and columns and a named
#'   `"factors"` attribute.
#' @export
rsem_fit_normalization <- function(x) {
  .require_linear_scale(x, "count")
  m <- .expr_matrix(x)
  log_geomeans <- rowMeans(log(m))
  log_geomeans <- log_geomeans[is.finite(log_geomeans)]
  if (!length(log_geomeans)) .stopf("The reference needs at least one gene positive in every sample.")
  structure(list(log_geomeans = log_geomeans, samples = colnames(m),
                 input = .reference_input(x), row_ids = .reference_ids(x, m)),
            class = "rsem_normalization")
}

#' @rdname rsem_fit_normalization
#' @export
rsem_apply_normalization <- function(x, reference) {
  .require_linear_scale(x, "count")
  if (!inherits(reference, "rsem_normalization") || !is.list(reference)) {
    .stopf("`reference` must be a valid result of rsem_fit_normalization().")
  }
  g <- reference$log_geomeans
  if (!is.numeric(g) || !length(g) ||
      any(!is.finite(g)) || is.null(names(g)) || anyNA(names(g)) ||
      any(!nzchar(names(g))) || anyDuplicated(names(g))) {
    .stopf("`reference` must be a valid result of rsem_fit_normalization().")
  }
  m <- .expr_matrix(x)
  .check_reference_input(x, m, reference)
  g <- g[match(rownames(m), names(g))]
  factors <- vapply(seq_len(ncol(m)), function(j) {
    usable <- is.finite(g) & m[, j] > 0
    if (!any(usable)) .stopf("Sample '%s' has no positive counts for reference genes.", colnames(m)[j])
    exp(stats::median(log(m[usable, j]) - g[usable]))
  }, numeric(1))
  names(factors) <- colnames(m)
  if (any(!is.finite(factors) | factors <= 0)) .stopf("Fixed size factors must be finite and positive.")
  out <- sweep(m, 2L, factors, "/")
  if (any(!is.finite(out))) .stopf("Fixed normalization produced values outside the finite numeric range.")
  res <- .as_table(out, from = x, step = "normalize: fixed median of ratios", keep_expr = FALSE)
  attr(res, "factors") <- factors
  attr(res, "normalization") <- list(method = "fixed_median_ratio", input_expr = "count",
                                     factors = factors, reference = reference)
  .record_step_params(res, list(method = "fixed_median_ratio", reference_samples = reference$samples))
}
