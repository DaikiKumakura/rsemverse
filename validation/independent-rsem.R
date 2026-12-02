# Download published RSEM result tables from GEO and compare their import with
# independently parsed input and tximport. Run from the package root.
args <- commandArgs(trailingOnly = TRUE)
cache <- if (length(args)) args[[1L]] else file.path(tempdir(), "rsemverse-geo")
dir.create(cache, recursive = TRUE, showWarnings = FALSE)

library(rsemverse)
cohorts <- list(
  human = c("GSM6170623_BER667A62_R1", "GSM6170626_BER667A65_R1"),
  mouse = c("GSM8238372_AP7346", "GSM8238381_AP7356"),
  zebrafish = c("GSM6287846_results_no1", "GSM6287854_results_sd3"),
  white_footed_mouse = c("GSM8240328_Pero-M-1_none", "GSM8240329_Pero-M-2_none")
)
checksums <- c(
  GSM6170623_BER667A62_R1.genes.results.gz = "d3ab91a75db5151709e2f8219bee9457",
  GSM6170626_BER667A65_R1.genes.results.gz = "5c911b637fb1974afdcfbc3734c7cd72",
  GSM8238372_AP7346.genes.results.gz = "5c8561ec49a3b84a69f530b0c79fd46b",
  GSM8238381_AP7356.genes.results.gz = "b4823adc779c8953759aafff9df6e39d",
  GSM6287846_results_no1.genes.results.gz = "98ce40408f1b0579542175160b89ec7f",
  GSM6287854_results_sd3.genes.results.gz = "ec9ec0b8f15a0df8b596889b7019e665",
  GSM6287846_results_no1.isoforms.results.gz = "0d25beaf3666acc5c976c64a1bbbf4b3",
  GSM6287854_results_sd3.isoforms.results.gz = "b7231b58d9c892acc43e172803970d64",
  "GSM8240328_Pero-M-1_none.genes.results.gz" = "51d266813de9ccaf51af54ff00558745",
  "GSM8240329_Pero-M-2_none.genes.results.gz" = "b9d81118f738dbac1bde6a9a8ce086e1"
)
download <- function(s, type) {
  acc <- sub("_.*", "", s)
  family <- sub("[0-9]{3}$", "nnn", acc)
  file <- paste0(s, ".", type, ".results.gz")
  url <- sprintf("https://ftp.ncbi.nlm.nih.gov/geo/samples/%s/%s/suppl/%s", family, acc, file)
  dest <- file.path(cache, file)
  if (!file.exists(dest)) {
    part <- tempfile(tmpdir = cache)
    on.exit(unlink(part))
    status <- utils::download.file(url, part, mode = "wb", quiet = TRUE)
    stopifnot(status == 0, identical(unname(tools::md5sum(part)), checksums[[file]]), file.rename(part, dest))
  }
  stopifnot(identical(unname(tools::md5sum(dest)), checksums[[file]]))
  file
}
for (cohort in names(cohorts)) {
  samples <- cohorts[[cohort]]
  ids <- rev(sub("_.*", "", samples))
  files <- data.frame(sample_id = ids, type = "gene",
                      ref = rev(vapply(samples, download, "", type = "genes")))
  if (cohort == "zebrafish") {
    files <- rbind(files, transform(files, type = "isoform",
                                   ref = rev(vapply(samples, download, "", type = "isoforms"))))
  }
  manifest <- rsem_manifest(cache, files, run = list(source = "NCBI GEO"))
  checked <- rsem_check(cache, manifest, required_columns = c("expected_count", "TPM", "effective_length"))
  stopifnot(!any(checked$severity == "ERROR"))
  assays <- rsem_import(cache, manifest)
  rsem_validate(assays)
  stopifnot(identical(colnames(assays$count), ids))
  gene_files <- stats::setNames(file.path(cache, files$ref[files$type == "gene"]), ids)
  for (j in seq_along(gene_files)) {
    tab <- utils::read.delim(gene_files[[j]], check.names = FALSE, colClasses = c(gene_id = "character"))
    stopifnot(identical(rownames(assays$count), tab$gene_id),
              isTRUE(all.equal(assays$count[[j]], tab$expected_count)),
              isTRUE(all.equal(assays$tpm[[j]], tab$TPM)),
              isTRUE(all.equal(assays$length[[j]], tab$effective_length)))
  }
  if (requireNamespace("tximport", quietly = TRUE)) {
    expected <- tximport::tximport(gene_files, type = "rsem", txIn = FALSE)
    actual <- rsem_as_tximport(assays, zero_length = "keep")
    stopifnot(isTRUE(all.equal(actual, expected[names(actual)])))
  }
  if (cohort == "zebrafish") {
    result <- rsem_reconcile(cache, metadata = manifest)
    stopifnot(all(result$genes_without_isoforms == 0), all(result$isoform_genes_missing == 0),
              all(result$transcript_mapping_mismatch == 0))
  }
  cat(cohort, nrow(assays$count), "genes", ncol(assays$count), "samples\n")
}
