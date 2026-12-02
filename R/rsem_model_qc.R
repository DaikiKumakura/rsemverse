#' The fragment length distribution and read start positions learned by RSEM
#'
#' Reads the `*.model` file that `rsem-calculate-expression` writes (in
#' `<name>.stat/<name>.model`) for every sample, and returns what RSEM learned
#' about the library: the fragment length distribution (or the read length
#' distribution of single-end reads) and, when it was estimated, the read start
#' position distribution (RSPD), as numbers that can be compared between
#' samples. The plots of one sample are made by RSEM's own `rsem-plot-model`;
#' this function does not draw.
#'
#' @section What is read:
#' Following RSEM's `model_file_description.txt`: the model type (0 single-end
#' without quality scores, 1 single-end with, 2 paired-end without, 3
#' paired-end with), the probability of a read from the forward strand, the
#' fragment length distribution (`(lower, upper]`, one probability per length),
#' the optional read length distribution of single-end models or the mate
#' length distribution of paired-end models, and the read
#' start position distribution (bins of a transcript). In the files RSEM
#' 1.3.3 wrote for the test data of this package, the number of bins and their
#' probabilities follow the flag only when the RSPD was estimated
#' (`--estimate-rspd`); without it the flag is followed by the next section.
#'
#' `forward_prob` is the strand probability that the run was given (`--strandedness`,
#' or 0.5 for none), written into the model; it is not learned from the reads.
#'
#' Without `--estimate-rspd` RSEM assumes that reads start uniformly along a
#' transcript, so a flat RSPD is not evidence that the library has no 3'
#' bias; `rspd_estimated` says which case it is. With single-end reads and no
#' `--fragment-length-mean`, the distribution is that of the reads, not of the
#' fragments.
#'
#' @inheritParams rsem_mapping_qc
#' @param include_error Read the sequencing error section and include
#'   `sequencing_error` in the result. Default false.
#' @return A list of data frames:
#'   * `sample_summary`: per sample `model_type`, `forward_prob`,
#'     `length_lower` and `length_upper` (bounds of the distribution),
#'     `length_mean`, `length_sd` and `length_mode` of the fragment (or read)
#'     lengths, `rspd_estimated` and `rspd_bins`;
#'   * `length_distribution`: `sample_id`, `length`, `probability`;
#'   * `rspd`: `sample_id`, `bin` and `probability`, only for the samples in
#'     which it was estimated;
#'   * `read_length_distribution`: optional single-end read length and
#'     paired-end mate length distributions, with the same columns as
#'     `length_distribution`.
#' @examples
#' f <- tempfile(fileext = ".model")
#' writeLines(c("0", "", "0.5", "", "9 13 4", "0.1 0.4 0.4 0.1", "", "0", "", "1", "2", "0.25 0.75"), f)
#' rsem_model_qc(dirname(f), metadata = NULL)$sample_summary
#' @export
rsem_model_qc <- function(data = "data", metadata = NULL, sample_from = "filename", include_error = FALSE) {
  if (!isTRUE(include_error) && !identical(include_error, FALSE)) .stopf("`include_error` must be TRUE or FALSE.")
  samples <- if (is.null(metadata)) {
    .discover_samples(data, "model", .choice(sample_from, c("filename", "parent_dir"), "sample_from"))
  } else {
    .read_samples(data, metadata, "model")
  }
  parsed <- lapply(seq_len(nrow(samples)), function(i) {
    .read_model(samples$path[[i]], samples$sample_id[[i]], samples$ref[[i]], error_profile = include_error)
  })
  summary <- do.call(rbind, lapply(parsed, `[[`, "summary"))
  length_distribution <- do.call(rbind, lapply(parsed, `[[`, "length"))
  rspd_tabs <- Filter(Negate(is.null), lapply(parsed, `[[`, "rspd"))
  rspd <- if (length(rspd_tabs)) do.call(rbind, rspd_tabs) else data.frame(sample_id = character(0), bin = integer(0), probability = numeric(0))
  rownames(summary) <- rownames(length_distribution) <- rownames(rspd) <- NULL
  message(sprintf(
    "rsem_model_qc: %d samples; mean fragment length %s to %s; read start positions estimated for %d",
    nrow(summary), format(signif(min(summary$length_mean), 4)), format(signif(max(summary$length_mean), 4)), sum(summary$rspd_estimated)
  ))
  optional <- do.call(rbind, lapply(parsed, `[[`, "read_length"))
  if (is.null(optional)) optional <- length_distribution[FALSE, , drop = FALSE]
  out <- list(sample_summary = summary, length_distribution = length_distribution, rspd = rspd,
              read_length_distribution = optional)
  if (include_error) out$sequencing_error <- do.call(rbind, lapply(parsed, `[[`, "sequencing_error"))
  out
}

# The first sections of a .model file. Blank lines separate sections, the numbers are read in order.
.read_model <- function(path, sample_id, ref, error_profile = FALSE) {
  label <- sprintf("%s (sample %s)", ref, sample_id)
  tok <- scan(path, what = "", quiet = TRUE)
  pos <- 0L
  take <- function(n, what) {
    if (pos + n > length(tok)) .stopf("%s is not an RSEM .model file: it ends inside %s.", label, what)
    out <- suppressWarnings(as.numeric(tok[pos + seq_len(n)]))
    if (anyNA(out) || any(!is.finite(out))) .stopf("%s is not an RSEM .model file: %s has values that are not numbers.", label, what)
    pos <<- pos + n
    out
  }
  dist <- function(what) {
    b <- take(3L, paste(what, "bounds"))
    if (any(b != round(b))) .stopf("%s: the bounds and span of the %s are not whole numbers.", label, what)
    if (b[3L] != b[2L] - b[1L] || b[3L] < 1) .stopf("%s: the span of the %s (%s) is not upper - lower.", label, what, format(b[3L]))
    p <- take(b[3L], paste("the", what))
    if (any(p < 0) || any(p > 1)) .stopf("%s: the %s has a probability outside 0 to 1.", label, what)
    if (abs(sum(p) - 1) > 1e-3) .stopf("%s: the probabilities of the %s do not add up to 1.", label, what)
    list(lower = b[1L], upper = b[2L], prob = p, len = b[1L] + seq_len(b[3L]))
  }
  model_type <- take(1L, "the model type")
  if (!model_type %in% 0:3) .stopf("%s: the model type (%s) is not 0, 1, 2 or 3.", label, format(model_type))
  forward <- take(1L, "the forward probability")
  if (forward < 0 || forward > 1) .stopf("%s: the forward probability (%s) is outside 0 to 1.", label, format(forward))
  fl <- dist("fragment length distribution")
  rl <- NULL
  if (model_type < 2) {
    has_optional <- take(1L, "the optional read length flag")
    if (!has_optional %in% 0:1) .stopf("%s: the optional read length flag (%s) is not 0 or 1.", label, format(has_optional))
    if (has_optional == 1) rl <- dist("read length distribution")
  } else {
    rl <- dist("mate length distribution")
  }
  est <- take(1L, "the RSPD flag")
  if (!est %in% 0:1) .stopf("%s: the RSPD flag (%s) is not 0 or 1.", label, format(est))
  rspd <- NULL
  bins <- NA_integer_
  if (est == 1) {
    bins <- take(1L, "the number of RSPD bins")
    if (bins < 1 || bins != round(bins)) .stopf("%s: the number of RSPD bins (%s) is not a positive integer.", label, format(bins))
    p <- take(bins, "the RSPD")
    if (any(p < 0) || any(p > 1)) .stopf("%s: the RSPD has a probability outside 0 to 1.", label)
    if (abs(sum(p) - 1) > 1e-3) .stopf("%s: the RSPD probabilities do not add up to 1.", label)
    rspd <- data.frame(sample_id = sample_id, bin = seq_len(bins), probability = p, stringsAsFactors = FALSE)
  }
  error <- NULL
  if (error_profile) {
    scored <- model_type %in% c(1, 3)
    if (scored) {
      states <- take(1L, "the quality score model size")
      if (states < 1 || states != floor(states)) .stopf("%s: invalid quality score model size.", label)
      q <- take(states * (states + 1), "the quality score model")
      if (any(q < 0 | q > 1)) .stopf("%s: invalid quality score probabilities.", label)
    }
    dims <- take(2L, "the sequencing error model dimensions")
    if (dims[1L] < 1 || dims[1L] != floor(dims[1L]) || dims[2L] != 5 ||
        (scored && dims[1L] != states)) .stopf("%s: invalid sequencing error model dimensions.", label)
    p <- take(dims[1L] * 25, "the sequencing error probabilities")
    if (any(p < 0 | p > 1)) .stopf("%s: invalid sequencing error probabilities.", label)
    bases <- c("A", "C", "G", "T", "N")
    rows <- matrix(p, ncol = 5L, byrow = TRUE)
    mass <- rowSums(rows)
    if (any(mass != 0 & abs(mass - 1) > 1e-3)) .stopf("%s: sequencing error probabilities do not sum to 1.", label)
    same <- rows[cbind(seq_len(nrow(rows)), rep(seq_len(5L), dims[1L]))]
    error <- data.frame(sample_id = sample_id, model_type = model_type,
                        axis = if (scored) "quality_score" else "read_position",
                        index = rep(seq_len(dims[1L]) - 1L, each = 5L),
                        reference_base = rep(bases, dims[1L]),
                        error_probability = ifelse(mass > 0, pmax(0, mass - same), NA_real_))
  }
  mu <- sum(fl$len * fl$prob)
  list(
    summary = data.frame(
      sample_id = sample_id, model_type = model_type, forward_prob = forward, length_lower = fl$lower, length_upper = fl$upper,
      length_mean = mu, length_sd = sqrt(sum(fl$prob * (fl$len - mu)^2)), length_mode = fl$len[[which.max(fl$prob)]],
      rspd_estimated = est == 1, rspd_bins = as.integer(bins), stringsAsFactors = FALSE
    ),
    length = data.frame(sample_id = sample_id, length = fl$len, probability = fl$prob, stringsAsFactors = FALSE),
    rspd = rspd,
    read_length = if (!is.null(rl)) data.frame(sample_id = sample_id, length = rl$len, probability = rl$prob),
    sequencing_error = error
  )
}

#' The share of reads that RSEM explains as background noise
#'
#' Reads the `*.theta` file that `rsem-calculate-expression` writes (in
#' `<name>.stat/<name>.theta`) and returns the first value of the estimated
#' read-generating probabilities: the share of reads from the noise isoform that
#' RSEM adds to its model. The file has the number of values on its first
#' line, the probabilities before a correction on the second line, and after
#' it on the third line (the correction takes the reads of transcripts with an
#' effective length of 0 out); the third line is the one RSEM's simulator
#' uses as the noise share.
#'
#' The noise share is not the share of unalignable reads of
#' [rsem_mapping_qc()]: in the toy data of this package, where the only
#' reads that align nowhere are the added ones, the second-line value equals
#' `N0 / N_tot` and the third-line value `N0 / (N_tot - reads of the transcript
#' with effective length 0)`, but in real data noise also takes alignable reads
#' that no transcript explains. It depends on the model and the reference, and
#' is for comparing samples of one data set, not a quality threshold.
#'
#' @inheritParams rsem_mapping_qc
#' @param transcript_count Optional transcript counts for the samples, in
#'   sample order or named by sample ID. The noise component is counted
#'   separately.
#' @return A data frame with one row per sample: `sample_id`,
#'   `n_components` (the number of values per line, the noise and the
#'   transcripts), `noise_fraction` (third line) and `noise_fraction_uncorrected`
#'   (second line).
#' @examples
#' f <- tempfile(fileext = ".theta")
#' writeLines(c("3", "0.1 0.5 0.4", "0.125 0.5 0.375"), f)
#' rsem_noise_qc(dirname(f), metadata = NULL)
#' @export
rsem_noise_qc <- function(data = "data", metadata = NULL, sample_from = "filename", transcript_count = NULL) {
  samples <- if (is.null(metadata)) {
    .discover_samples(data, "theta", .choice(sample_from, c("filename", "parent_dir"), "sample_from"))
  } else {
    .read_samples(data, metadata, "theta")
  }
  rows <- lapply(seq_len(nrow(samples)), function(i) {
    label <- sprintf("%s (sample %s)", samples$ref[[i]], samples$sample_id[[i]])
    lines <- readLines(samples$path[[i]], n = 3L, warn = FALSE)
    num <- lapply(lines, function(l) suppressWarnings(as.numeric(strsplit(trimws(l), "[[:space:]]+")[[1L]])))
    n <- if (length(num) >= 1L && length(num[[1L]]) == 1L) num[[1L]] else NA_real_
    ok <- length(num) == 3L && !is.na(n) && n >= 1 && n == round(n) && length(num[[2L]]) == n && length(num[[3L]]) == n &&
      !anyNA(unlist(num)) && all(unlist(num[2:3]) >= 0 & unlist(num[2:3]) <= 1)
    if (!ok) .stopf("%s is not an RSEM .theta file: expected the number of values and two lines of that many probabilities.", label)
    if (abs(sum(num[[2L]]) - 1) > 1e-3 || abs(sum(num[[3L]]) - 1) > 1e-3) .stopf("%s: the probabilities do not add up to 1.", label)
    data.frame(
      sample_id = samples$sample_id[[i]], n_components = as.integer(n), noise_fraction = num[[3L]][[1L]],
      noise_fraction_uncorrected = num[[2L]][[1L]], stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  if (is.null(transcript_count) && inherits(metadata, "rsem_manifest")) {
    iso <- .manifest_samples(metadata, "isoform", optional = TRUE)
    idx <- if (!is.null(iso)) match(out$sample_id, iso$sample_id)
    present <- which(!is.na(idx))
    for (j in present) {
      tx <- .fread_rsem(iso$path[idx[j]], select = "transcript_id", colClasses = "character")
      if (out$n_components[j] != nrow(tx) + 1L) {
        .stopf("Sample '%s': .theta component count must equal transcript count plus one.", out$sample_id[j])
      }
    }
  }
  if (!is.null(transcript_count)) {
    if (!is.numeric(transcript_count) || length(transcript_count) != nrow(out) ||
        any(!is.finite(transcript_count) | transcript_count < 0 | transcript_count != floor(transcript_count))) {
      .stopf("`transcript_count` needs one nonnegative integer per sample.")
    }
    if (!is.null(names(transcript_count))) {
      if (anyDuplicated(names(transcript_count)) || !setequal(names(transcript_count), out$sample_id)) {
        .stopf("Names of `transcript_count` must match the sample IDs.")
      }
      transcript_count <- transcript_count[out$sample_id]
    }
    wrong <- out$n_components != transcript_count + 1
    if (any(wrong)) .stopf(".theta component count must equal transcript count plus one for: %s.", toString(out$sample_id[wrong]))
  }
  message(sprintf("rsem_noise_qc: %d samples; noise fraction %s to %s", nrow(out), format(signif(min(out$noise_fraction), 3)), format(signif(max(out$noise_fraction), 3))))
  out
}

#' Summarize the RSEM sequencing error model
#'
#' @inheritParams rsem_mapping_qc
#' @return One row per sample, reference base, and zero-based position or
#'   quality score index. Error probability is the probability mass on bases
#'   different from the modeled reference base. Unestimated rows give NA.
#' @export
rsem_model_error_profile <- function(data = "data", metadata = NULL, sample_from = "filename") {
  samples <- if (is.null(metadata)) {
    .discover_samples(data, "model", .choice(sample_from, c("filename", "parent_dir"), "sample_from"))
  } else .read_samples(data, metadata, "model")
  do.call(rbind, lapply(seq_len(nrow(samples)), function(i) {
    .read_model(samples$path[[i]], samples$sample_id[[i]], samples$ref[[i]], error_profile = TRUE)$sequencing_error
  }))
}
