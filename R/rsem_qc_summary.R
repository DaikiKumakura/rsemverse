#' One table of the quality numbers of every sample
#'
#' Puts the numbers that RSEM wrote about each sample next to each other: how the reads were assigned
#' (`.cnt`, [rsem_mapping_qc()]), what model was learned (`.model`, [rsem_model_qc()]), the noise share
#' (`.theta`, [rsem_noise_qc()]) and a few numbers of the gene results. It repeats no calculation of
#' those functions; it joins their results by sample and says whether the files agree.
#'
#' The `.cnt`, `.model` and `.theta` files are looked for under `data` (RSEM writes them in
#' `<name>.stat/`); a kind that is not there is left out with a message, so the table also works for
#' results that were copied without their `.stat` folders. The samples are named after the files, as in
#' [rsem_read()], so `A.genes.results` and `A.stat/A.cnt` are the sample `A`.
#' An [rsem_manifest()] can supply explicit sample and file mappings.
#' A missing auxiliary file gives missing fields. A malformed file raises
#' an error naming that file.
#'
#' @inheritParams rsem_mapping_qc
#' @return A data frame with one row per sample (the samples of the gene results): `sample_id`;
#'   from the gene results `genes`, `tpm_total`, `genes_zero_length` (effective length 0) and
#'   `genes_detected` (TPM of at least 1); from the `.cnt` file `n_total`, `alignable_fraction`,
#'   `unique_gene_fraction`, `uncertain_fraction`, `alignments_per_read` and `read_type`; from the
#'   `.model` file `model_type`, `forward_prob`, `length_mean`, `length_sd` and `rspd_estimated`; from the
#'   `.theta` file `noise_fraction`; and `files_agree`, `FALSE` when the read type of the `.cnt` file is
#'   not the model type of the `.model` file (`NA` when one of them is missing).
#' @examples
#' \dontrun{
#' "rsem" |> rsem_qc_summary()
#' }
#' @export
rsem_qc_summary <- function(data = "data", metadata = NULL, sample_from = "filename") {
  sample_from <- .choice(sample_from, c("filename", "parent_dir"), "sample_from")
  samples <- suppressMessages(
    if (is.null(metadata)) .discover_samples(data, "gene", sample_from) else .read_samples(data, metadata)
  )
  rows <- lapply(seq_len(nrow(samples)), function(i) {
    x <- .fread_rsem(samples$path[[i]], select = c("TPM", "effective_length"))
    for (col in c("TPM", "effective_length")) {
      v <- x[[col]]
      if (!is.numeric(v) || any(!is.finite(v) | v < 0)) {
        .stopf("%s has invalid values in '%s'.", samples$ref[[i]], col)
      }
    }
    data.frame(
      sample_id = samples$sample_id[[i]], genes = nrow(x), tpm_total = sum(x$TPM), genes_zero_length = sum(x$effective_length == 0),
      genes_detected = sum(x$TPM >= 1), stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  part <- function(type, f) {
    absent <- function() {
      message(sprintf("rsem_qc_summary: no .%s files matched the samples, left out", type))
      NULL
    }
    if (inherits(metadata, "rsem_manifest")) {
      mapped <- metadata[metadata$sample_id %in% samples$sample_id, , drop = FALSE]
      if (is.null(.manifest_samples(mapped, type, optional = TRUE))) return(absent())
      return(suppressMessages(f(data, metadata = mapped)))
    }
    discovered <- .discover_samples(data, type, sample_from, optional = TRUE)
    if (is.null(discovered)) return(absent())
    if (!is.null(metadata)) {
      source_ids <- if (sample_from == "filename") {
        sub("\\.genes\\.results(\\.gz)?$", "", basename(samples$ref))
      } else basename(dirname(samples$ref))
      if (anyDuplicated(source_ids)) .stopf("Ambiguous file-to-sample mapping; supply an RSEM manifest.")
      idx <- match(discovered$sample_id, source_ids)
      discovered <- discovered[!is.na(idx), , drop = FALSE]
      if (!nrow(discovered)) return(absent())
      discovered$sample_id <- samples$sample_id[idx[!is.na(idx)]]
    }
    discovered$type <- type
    mapped <- rsem_manifest(data, discovered)
    suppressMessages(f(data, metadata = mapped))
  }
  join <- function(out, tab, keep) {
    if (is.null(tab)) return(out)
    tab <- tab[, c("sample_id", keep), drop = FALSE]
    merge(out, tab, by = "sample_id", all.x = TRUE, sort = FALSE)
  }
  cnt <- part("cnt", rsem_mapping_qc)
  model <- part("model", rsem_model_qc)
  mod <- model$sample_summary
  th <- part("theta", rsem_noise_qc)
  out <- join(out, cnt, c("n_total", "alignable_fraction", "unique_gene_fraction", "uncertain_fraction", "alignments_per_read", "read_type"))
  out <- join(out, mod, c("model_type", "forward_prob", "length_mean", "length_sd", "rspd_estimated"))
  out <- join(out, th, "noise_fraction")
  out$files_agree <- if (all(c("read_type", "model_type") %in% names(out))) {
    ifelse(is.na(out$read_type) | is.na(out$model_type), NA, out$read_type == out$model_type)
  } else {
    NA
  }
  out <- out[match(samples$sample_id, out$sample_id), , drop = FALSE]
  rownames(out) <- NULL
  message(sprintf(
    "rsem_qc_summary: %d samples; %s", nrow(out),
    paste(c("genes", if (!is.null(cnt)) ".cnt", if (!is.null(mod)) ".model", if (!is.null(th)) ".theta"), collapse = ", ")
  ))
  if (isFALSE(all(out$files_agree %in% TRUE | is.na(out$files_agree)))) {
    warning("The read type of the .cnt file differs from the model type of the .model file for: ",
            paste(out$sample_id[which(out$files_agree %in% FALSE)], collapse = ", "), call. = FALSE)
  }
  out
}
