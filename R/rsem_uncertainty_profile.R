#' Summarize RSEM posterior uncertainty by feature and sample
#'
#' @param x An object from [rsem_import()] containing `pme_count`,
#'   `count_sd`, `pme_tpm`, `tpm_ci_lower`, `tpm_ci_upper`,
#'   `tpm_cqv` and `fpkm_cqv`.
#' @return A data frame with posterior count mean and SD, count CV, TPM
#'   credible interval width, width divided by posterior mean TPM, and
#'   TPM and FPKM CQV. Ratios with zero denominators are NA.
#' @export
rsem_uncertainty_profile <- function(x) {
  need <- c("pme_count", "count_sd", "pme_tpm", "tpm_ci_lower", "tpm_ci_upper", "tpm_cqv", "fpkm_cqv")
  if (!inherits(x, "rsem_assays") || !all(need %in% names(x))) {
    .stopf("`x` requires the posterior assays: %s.", toString(need))
  }
  rsem_validate(x)
  tab <- lapply(need, function(a) {
    .require_linear_scale(x[[a]], a)
    .checked_rsem_values(as.matrix(x[[a]]), .read_columns[[a]], a)
  })
  names(tab) <- need
  m <- tab$pme_count
  width <- tab$tpm_ci_upper - tab$tpm_ci_lower
  if (any(width < 0)) .stopf("A TPM credible interval has its upper bound below its lower bound.")
  ratio <- function(v, d) {
    ans <- v / d
    ans[!is.finite(ans)] <- NA_real_
    as.vector(ans)
  }
  data.frame(
    feature_id = rep(rownames(m), ncol(m)), sample_id = rep(colnames(m), each = nrow(m)),
    posterior_mean_count = as.vector(m), posterior_count_sd = as.vector(tab$count_sd),
    count_cv = ratio(tab$count_sd, m), tpm_interval_width = as.vector(width),
    relative_tpm_interval_width = ratio(width, tab$pme_tpm),
    tpm_cqv = as.vector(tab$tpm_cqv), fpkm_cqv = as.vector(tab$fpkm_cqv)
  )
}
