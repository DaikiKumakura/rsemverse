#' How the isoforms of each gene share its expression
#'
#' For every gene with at least two transcripts, and every sample, describes the split of the gene's
#' TPM among its transcripts: the share of the dominant transcript, the number of transcripts above a
#' share, and the Shannon entropy of the shares, with `exp(entropy)` as the effective number of
#' isoforms. These are descriptions of one sample; they are not a test of a change of isoform usage
#' between conditions (see `edgeR::catchRSEM()`, DRIMSeq or DEXSeq for that).
#'
#' The share of a transcript is its TPM divided by the TPM of its gene (the sum over its
#' transcripts). When the gene has no TPM in a sample the shares do not exist and every number is `NA`, not 0.
#' `IsoPct` of RSEM is the same share in percent; a gene with one transcript has `IsoPct` 100 whether it
#' is expressed or not, and is left out here.
#'
#' @param x A table of transcript TPM made by `rsem_read(level = "isoform", expr = "tpm")`.
#' @param tx2gene The transcript-to-gene table (`transcript_id`, `gene_id`); by default the attribute
#'   that [rsem_read()] sets.
#' @param min_share A transcript counts as expressed when its share is at least this (default 0.05).
#' @param min_gene_tpm Minimum gene TPM for computing usage statistics.
#' @param allow_partial If false (default), reject known incomplete transcript
#'   sets. If true, compute shares over the available transcripts. Completeness
#'   is evaluated against the original map from import or the supplied map.
#' @return A data frame with one row per gene and sample: `gene_id`, `sample_id`, `n_isoforms`
#'   (in the reference), `gene_tpm`, `dominant`, `dominant_share`, `n_expressed` (shares of at least
#'   `min_share`), `entropy` (natural logarithm), `effective_isoforms` and
#'   `denominator_complete`. Tied dominant IDs are joined by semicolons.
#' @examples
#' x <- data.frame(S1 = c(30, 10, 0, 0), S2 = c(0, 0, 0, 5), row.names = c("t1", "t2", "t3", "t4"))
#' tx <- data.frame(transcript_id = rownames(x), gene_id = c("g1", "g1", "g2", "g2"))
#' rsem_isoform_usage(x, tx2gene = tx)
#' @export
rsem_isoform_usage <- function(x, tx2gene = attr(x, "tx2gene", exact = TRUE), min_share = 0.05,
                               min_gene_tpm = 0, allow_partial = FALSE) {
  .require_linear_scale(x, "tpm")
  min_share <- .number(min_share, "min_share", lower = 0, upper = 1)
  min_gene_tpm <- .number(min_gene_tpm, "min_gene_tpm", lower = 0)
  if (!isTRUE(allow_partial) && !identical(allow_partial, FALSE)) .stopf("`allow_partial` must be TRUE or FALSE.")
  m <- .expr_matrix(x)
  gene_of <- .match_tx2gene(tx2gene, rownames(m))
  full <- attr(x, "reference_tx2gene", exact = TRUE)
  if (is.null(full)) full <- tx2gene
  incomplete <- intersect(gene_of, full$gene_id[!full$transcript_id %in% rownames(m)])
  if (length(incomplete) && !allow_partial) {
    .stopf("Incomplete transcript denominators for %d genes. Supply all transcripts or use allow_partial = TRUE.", length(incomplete))
  }
  groups <- split(seq_along(gene_of), gene_of)
  groups <- groups[lengths(groups) >= 2L | names(groups) %in% incomplete]
  rows <- lapply(names(groups), function(g) {
    idx <- groups[[g]]
    sub <- m[idx, , drop = FALSE]
    tot <- colSums(sub)
    if (any(!is.finite(tot))) .stopf("Gene '%s' has a nonfinite TPM total.", g)
    valid <- tot > 0 & tot >= min_gene_tpm
    p <- sweep(sub, 2L, ifelse(valid, tot, 1), "/")
    entropy <- -colSums(p * log(ifelse(p > 0, p, 1)))
    maxshare <- apply(p, 2L, max)
    tied <- sweep(p, 2L, maxshare, "==")
    dominant <- vapply(seq_len(ncol(m)), function(j) {
      if (!valid[j]) NA_character_ else paste(sort(rownames(sub)[tied[, j]], method = "radix"), collapse = ";")
    }, character(1))
    data.frame(gene_id = g, sample_id = colnames(m), n_isoforms = length(idx), gene_tpm = tot,
               dominant = dominant, dominant_share = ifelse(valid, maxshare, NA_real_),
               n_expressed = ifelse(valid, colSums(p >= min_share), NA_integer_),
               entropy = ifelse(valid, entropy, NA_real_), effective_isoforms = ifelse(valid, exp(entropy), NA_real_))
  })
  out <- if (length(rows)) do.call(rbind, rows) else data.frame(
    gene_id = character(0), sample_id = character(0), n_isoforms = integer(0), gene_tpm = numeric(0), dominant = character(0),
    dominant_share = numeric(0), n_expressed = integer(0), entropy = numeric(0), effective_isoforms = numeric(0)
  )
  out$denominator_complete <- !out$gene_id %in% incomplete
  rownames(out) <- NULL
  message(sprintf(
    "rsem_isoform_usage: %d genes with several transcripts, %d samples; %d gene-sample pairs without TPM",
    length(groups), ncol(m), sum(is.na(out$entropy))
  ))
  out
}
