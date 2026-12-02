#' Validate expression tables and synchronized RSEM assays
#'
#' Checks values, identifiers, and the row and sample order in multi-assay
#' objects. Signed values are allowed for tables carrying transformation
#' metadata. CQV assays may have missing values.
#' @param x An expression table or an `rsem_assays` object.
#' @return Invisibly returns `x` on success. An invalid object raises an error.
#' @export
rsem_validate <- function(x) {
  if (inherits(x, "rsem_assays") &&
      (!is.list(x) || !length(x) || is.null(names(x)) || anyNA(names(x)) ||
       any(!nzchar(names(x))) || anyDuplicated(names(x)))) {
    .stopf("An rsem_assays object needs uniquely named assays.")
  }
  multi <- inherits(x, "rsem_assays")
  tabs <- if (multi) x else list(x = x)
  dims <- lapply(seq_along(tabs), function(i) {
    tab <- tabs[[i]]
    expr <- attr(tab, "expr", exact = TRUE)
    assay <- names(tabs)[i]
    if (multi && !is.null(expr) && !identical(expr, assay)) {
      .stopf("Assay '%s' records a different expression unit ('%s').", assay, expr)
    }
    m <- .expr_matrix(tab, nonnegative = !length(attr(tab, "transform", exact = TRUE)),
                      allow_na = any(c(expr, assay) %in% c("tpm_cqv", "fpkm_cqv")) ||
                        !is.null(attr(tab, "reference", exact = TRUE)), arg = assay)
    if (multi && !identical(dimnames(tab), dimnames(m))) {
      .stopf("Assay '%s' needs numeric columns with feature IDs in the row names.", assay)
    }
    if (multi && assay %in% .read_exprs && !length(attr(tab, "transform", exact = TRUE)) &&
        is.null(attr(tab, "normalization", exact = TRUE))) {
      .checked_rsem_values(m, .read_columns[[assay]], assay)
    }
    dimnames(m)
  })
  if (!all(vapply(dims, identical, logical(1), dims[[1L]]))) {
    .stopf("All assays need identical row IDs and sample IDs in the same order.")
  }
  rows <- dims[[1L]][[1L]]
  ids <- attr(x, "gene_ids", exact = TRUE)
  if (!is.null(ids) && (!is.data.frame(ids) || !all(c("gene", "gene_id") %in% names(ids)) ||
      anyNA(ids[c("gene", "gene_id")]) || any(!nzchar(trimws(ids$gene_id))) ||
      !all(rows %in% ids$gene))) {
    .stopf("The gene_ids attribute does not map every feature to a valid original gene ID.")
  }
  tx <- attr(x, "tx2gene", exact = TRUE)
  if (!is.null(tx)) .match_tx2gene(tx, rows)
  invisible(x)
}
