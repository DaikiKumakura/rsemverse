test_that("quantile normalization handles singleton dimensions, ties and zeros", {
  matrices <- list(matrix(c(2, 8), 1), matrix(c(1, 4, 8), 3),
                   cbind(c(1, 1, 1, 9), c(2, 4, 8, 20)), matrix(0, 4, 2))
  expected <- list(matrix(5, 1, 2), matrices[[2L]],
                   cbind(c(2.5, 2.5, 2.5, 14.5), c(1.5, 2.5, 4.5, 14.5)), matrices[[4L]])
  for (i in seq_along(matrices)) {
    m <- matrices[[i]]
    dimnames(m) <- list(paste0("g", seq_len(nrow(m))), paste0("s", seq_len(ncol(m))))
    out <- as.matrix(suppressMessages(rsem_normalize(m, "tpm", "quantile")))
    expect_equal(unname(out), expected[[i]])
    # limma 3.66 cannot interpolate when there is a single gene.
    if (requireNamespace("limma", quietly = TRUE) && nrow(m) > 1L) {
      expect_equal(unname(out), unname(limma::normalizeQuantiles(m)))
    }
  }
})

test_that("sample-wise normalization agrees with edgeR and DESeq2", {
  skip_if_not_installed("edgeR")
  skip_if_not_installed("DESeq2")
  m <- matrix(c(4, 2, 8, 16, 7, 12, 3, 9, 28, 1, 9, 14), 4,
              dimnames = list(paste0("g", 1:4), paste0("s", 1:3)))
  for (method in c("TMM", "TMMwsp", "upperquartile")) {
    ours <- c(TMM = "tmm", TMMwsp = "tmmwsp", upperquartile = "upper_quartile")[[method]]
    f <- edgeR::calcNormFactors(m, method = method)
    expected <- edgeR::cpm(m, lib.size = colSums(m) * f)
    expect_equal(as.matrix(suppressMessages(rsem_normalize(m, "count", ours))), expected)
  }
  expected <- sweep(m, 2, DESeq2::estimateSizeFactorsForMatrix(m), "/")
  expect_equal(as.matrix(suppressMessages(rsem_normalize(m, "count", "deseq2"))), expected)
})

test_that("CPM can use original sample totals after filtering", {
  x <- matrix(c(100, 200), 1, dimnames = list("g", c("a", "b")))
  out <- suppressMessages(rsem_normalize(x, "count", "cpm", library_size = c(b = 2e7, a = 1e7)))
  expect_equal(as.numeric(out[1, ]), c(10, 10))
  expect_error(rsem_normalize(x, "count", "cpm", c(a = 1, z = 2)), "sample IDs")
  expect_error(rsem_normalize(x, "count", "cpm", c(Inf, 2)), "finite positive")
})

test_that("fixed normalization is independent of target cohort composition", {
  x <- matrix(c(4, 16, 16, 64), 2, dimnames = list(c("g1", "g2"), c("a", "b")))
  ref <- rsem_fit_normalization(x)
  target <- matrix(c(20, 80), 2, dimnames = list(rownames(x), "target"))
  other <- matrix(seq_len(200), 2, dimnames = list(rownames(x), paste0("extra", seq_len(100))))
  alone <- rsem_apply_normalization(target, ref)
  together <- rsem_apply_normalization(cbind(other, target), ref)
  expect_equal(alone$target, c(8, 32))
  expect_identical(together$target, alone$target)
  expect_error(rsem_apply_normalization(target * 0, ref), "target.*no positive")
})

test_that("the common result parser rejects malformed rows in read and check", {
  d <- tempfile()
  dir.create(d)
  header <- "gene_id\ttranscript_id(s)\texpected_count\tTPM\teffective_length"
  for (bad in c("", "g2\tt2\t3", "g2\tt2\t3\t6\t100\textra")) {
    for (s in c("A", "B")) {
      writeLines(c(header, "g1\tt1\t1\t2\t100", bad, "g3\tt3\t1\t2\t100"),
                 file.path(d, paste0(s, ".genes.results")))
    }
    expect_error(suppressMessages(rsem_read(d, NULL, expr = "count", id = "original")), "line 3")
    chk <- suppressMessages(rsem_check(d))
    expect_equal(sort(chk$sample_id[chk$severity == "ERROR"]), c("A", "B"))
  }
})

test_that("the manifest preserves renamed sample and multi-assay ordering", {
  d <- tempfile()
  dir.create(d)
  files <- data.frame(sample_id = c("Second", "First"), type = "gene", ref = c("b", "a"))
  for (i in 1:2) {
    writeLines(c("gene_id\texpected_count\tTPM\teffective_length",
                 paste("g1", 10 * i, 2 * i, 100, sep = "\t"), "g2\t0\t0\t100"),
               file.path(d, files$ref[i]))
  }
  manifest <- rsem_manifest(d, files, reference = "ref-v1")
  a <- suppressMessages(rsem_import(d, manifest))
  expect_identical(colnames(a$count), files$sample_id)
  expect_identical(attr(a, "provenance")$reference, "ref-v1")
  b <- suppressMessages(rsem_filter(a, method = "nonzero"))
  expect_true(all(vapply(b, function(m) identical(rownames(m), "g1"), logical(1))))
  c <- a["g1", c("First", "Second")]
  expect_identical(colnames(c$count), c("First", "Second"))
  expect_equal(as.numeric(c$count[1, ]), c(20, 10))
  expect_identical(dimnames(c$count), dimnames(c$tpm))
  a$tpm <- a$tpm[, 2:1]
  expect_error(rsem_validate(a), "identical row IDs and sample IDs")
})

test_that("posterior uncertainty distinguishes undefined ratios from zero uncertainty", {
  as_assay <- function(v) data.frame(s = v, row.names = c("g1", "g2"))
  assays <- lapply(list(pme_count = c(0, 5), count_sd = c(0, 2), pme_tpm = c(0, 10),
                        tpm_ci_lower = c(0, 8), tpm_ci_upper = c(0, 12),
                        tpm_cqv = c(NA, 0.2), fpkm_cqv = c(NA, 0)), as_assay)
  class(assays) <- c("rsem_assays", "list")
  out <- rsem_uncertainty_profile(assays)
  expect_equal(out$count_cv, c(NA, 0.4))
  expect_equal(out$tpm_interval_width, c(0, 4))
  expect_equal(out$relative_tpm_interval_width, c(NA, 0.4))
  expect_equal(out$fpkm_cqv, c(NA, 0))
})

test_that("sequencing error parser handles all four RSEM model types", {
  d <- tempfile()
  dir.create(d)
  prob <- diag(5)
  prob[1L, 1:2] <- c(0.8, 0.2)
  rows <- apply(prob, 1L, paste, collapse = " ")
  for (type in 0:3) {
    scored <- type %in% c(1, 3)
    writeLines(c(as.character(type), "0.5", "49 50 1", "1",
                 if (type < 2L) "1", "49 50 1", "1", "0",
                 if (scored) c("1", "1", "1"), "1 5", rows),
               file.path(d, paste0("s", type, ".model")))
  }
  models <- suppressMessages(rsem_model_error_profile(d))
  expect_equal(nrow(models), 20L)
  expect_equal(models$error_probability[models$reference_base == "A"], rep(0.2, 4L))
  expect_equal(unique(models$axis), c("read_position", "quality_score"))
  lengths <- suppressMessages(rsem_model_qc(d))$read_length_distribution
  expect_identical(lengths$sample_id, paste0("s", 0:3))
})

test_that("reference application records missing rows and distinguishes input scales", {
  x <- data.frame(a = c(2, 3), b = c(3, 8), row.names = c("g1", "g2"))
  attr(x, "expr") <- "count"
  ref <- suppressMessages(rsem_fit_reference(x, c("a", "b")))
  y <- x[1L, , drop = FALSE]
  out <- suppressMessages(rsem_apply_reference(y, ref))
  expect_identical(attr(out, "reference_genes")$missing, "g2")
  attr(y, "expr") <- "tpm"
  expect_error(rsem_apply_reference(y, ref), "differ in expr")
})

test_that("reference compatibility distinguishes sequence and annotation checksums", {
  d <- tempfile()
  dir.create(d)
  files <- data.frame(sample_id = c("a", "b"), type = "gene", ref = c("a.tsv", "b.tsv"))
  writeLines(c("gene_id\texpected_count", "g\t2"), file.path(d, "a.tsv"))
  writeLines(c("gene_id\texpected_count", "g\t3"), file.path(d, "b.tsv"))
  fasta <- file.path(d, "ref.fa")
  gtf <- file.path(d, "ref.gtf")
  writeLines(c(">t1", "AAAA"), fasta)
  writeLines("# annotation A", gtf)
  read <- function() {
    manifest <- rsem_manifest(d, files, reference = list(sequence_file = fasta, annotation_file = gtf))
    suppressMessages(rsem_read(d, manifest, expr = "count", id = "original"))
  }
  x <- read()
  ref <- suppressMessages(rsem_fit_reference(x, c("a", "b")))
  writeLines("# annotation B", gtf)
  expect_error(rsem_apply_reference(read(), ref), "reference_annotation")
  writeLines("# annotation A", gtf)
  writeLines(c(">t1", "TTTT"), fasta)
  expect_error(rsem_apply_reference(read(), ref), "reference_sequence")
})

test_that("mapping QC rejects malformed files and preserves manifest sample IDs", {
  d <- tempfile()
  dir.create(d)
  files <- data.frame(sample_id = c("renamed", "renamed"), type = c("gene", "cnt"), ref = c("a.tsv", "x.cnt"))
  writeLines(c("gene_id\tTPM\teffective_length", "g\t1000000\t20"), file.path(d, "a.tsv"))
  cnt <- file.path(d, "x.cnt")
  writeLines(c("0 11 0 11", "11 0 0", "11 0", "0\t0", "1\t11", "Inf\t0"), cnt)
  manifest <- rsem_manifest(d, files)
  qc <- suppressMessages(rsem_qc_summary(d, manifest))
  expect_identical(qc$sample_id, "renamed")
  expect_equal(qc$n_total, 11)
  writeLines(c("0 11 0 11", "11 0 0", "11.5 0"), cnt)
  expect_error(suppressMessages(rsem_qc_summary(d, manifest)), "x.cnt.*RSEM")
  expect_error(rsem_alignment_profile(d, manifest), "x.cnt.*RSEM")
})

test_that("structured history and provenance survive writes", {
  x <- data.frame(a = c(0, 2), b = c(3, 4), row.names = c("g1", "g2"))
  y <- suppressMessages(rsem_transform(x, "log2", pseudocount = 0.5))
  history <- rsem_steps(y, "records")
  expect_equal(history$parameters[[1L]][[1L]]$parameters$pseudocount, 0.5)
  out <- tempfile(fileext = ".tsv")
  provenance <- tempfile(fileext = ".rds")
  suppressMessages(rsem_write(y, out, provenance_file = provenance))
  meta <- readRDS(provenance)
  expect_identical(meta$steps, history)
  expect_identical(meta$samples, c("a", "b"))
})

test_that("imported linear assays agree with tximport on RSEM output", {
  skip_if_not_installed("tximport")
  d <- testthat::test_path("fixtures", "rsem-real")
  paths <- stats::setNames(file.path(d, paste0(c("sampA", "sampB"), ".genes.results")), c("sampA", "sampB"))
  actual <- suppressMessages(rsem_as_tximport(rsem_import(d, NULL), zero_length = "keep"))
  expected <- suppressMessages(tximport::tximport(paths, type = "rsem", txIn = FALSE))
  expect_equal(actual, expected[names(actual)])
})

test_that("isoform usage marks incomplete denominators and tied dominant transcripts", {
  m <- matrix(c(2, 2), 2, dimnames = list(c("t2", "t1"), "s"))
  map <- data.frame(transcript_id = rownames(m), gene_id = "g")
  out <- suppressMessages(rsem_isoform_usage(m, map))
  expect_identical(out$dominant, "t1;t2")
  expect_error(rsem_isoform_usage(m[1, , drop = FALSE], map), "Incomplete transcript denominators")
  partial <- suppressMessages(rsem_isoform_usage(m[1, , drop = FALSE], map, allow_partial = TRUE))
  expect_false(partial$denominator_complete)
})

test_that("reference z-scores support median/MAD and a spread floor", {
  m <- matrix(c(10, 12, 11, 100, 20,
                5, 5.5, 6, 5.2, 9), nrow = 2, byrow = TRUE,
              dimnames = list(c("g1", "g2"), c("a", "b", "c", "d", "e")))
  x <- as.data.frame(m)
  ref <- suppressMessages(rsem_fit_reference(x, c("a", "b", "c", "d"), transform = "none", method = "mad"))
  expect_equal(unname(ref$mean), c(median(m[1, 1:4]), median(m[2, 1:4])))
  expect_equal(unname(ref$sd), c(stats::mad(m[1, 1:4]), stats::mad(m[2, 1:4])))
  expect_identical(ref$method, "mad")
  z <- suppressMessages(rsem_apply_reference(x, ref))
  expect_equal(z["g1", "e"], (20 - median(m[1, 1:4])) / stats::mad(m[1, 1:4]))
  fl <- suppressMessages(rsem_fit_reference(x, c("a", "b", "c", "d"), transform = "none", sd_floor = 50))
  expect_equal(unname(fl$sd[2]), 50)
  expect_message(rsem_fit_reference(x, c("a", "b"), transform = "none"), "fewer than 5")
  expect_error(rsem_fit_reference(x, c("a", "b"), method = "x"))
  expect_error(rsem_fit_reference(x, c("a", "b"), sd_floor = -1))
})
