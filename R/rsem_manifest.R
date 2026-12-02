#' Record sample files and RSEM run provenance
#'
#' @param data Directory containing the files.
#' @param files Optional data frame with `sample_id`, `type` and `ref` (path
#'   relative to `data`). Types are gene, isoform, cnt, model and theta.
#'   If omitted, files are discovered using RSEM suffixes.
#' @param sample_from Source of sample IDs during discovery, as in [rsem_read()].
#' @param reference Optional user-supplied reference identifier or metadata.
#'   A list may include `sequence_file` and `annotation_file` paths. Their
#'   MD5 checksums are stored in the reference metadata.
#' @param run Optional user-supplied information about the RSEM run.
#' @return An `rsem_manifest` data frame with resolved file paths and file
#'   sizes. Pass it as `metadata` to RSEM readers.
#' @export
rsem_manifest <- function(data = "data", files = NULL, sample_from = "filename",
                          reference = NULL, run = NULL) {
  if (!is.character(data) || length(data) != 1L || is.na(data) || !dir.exists(data)) {
    .stopf("`data` must be an existing directory.")
  }
  types <- names(.rsem_suffixes)
  if (is.null(files)) {
    sample_from <- .choice(sample_from, c("filename", "parent_dir"), "sample_from")
    found <- lapply(types, function(type) {
      x <- .discover_samples(data, type, sample_from, optional = TRUE)
      if (!is.null(x)) data.frame(sample_id = x$sample_id, type = type, ref = x$ref)
    })
    files <- do.call(rbind, found)
  }
  keys <- c("sample_id", "type", "ref")
  if (!is.data.frame(files) || !nrow(files) || !all(keys %in% names(files))) {
    .stopf("`files` needs at least one row and the columns sample_id, type and ref.")
  }
  out <- files[keys]
  out[] <- lapply(out, function(v) trimws(as.character(v)))
  if (anyNA(out) || any(vapply(out, function(v) any(!nzchar(v)), logical(1)))) {
    .stopf("Manifest sample IDs, types and file references must be nonempty.")
  }
  if (!all(out$type %in% types) || anyDuplicated(out[c("sample_id", "type")])) {
    .stopf("Manifest requires a valid file type and at most one file per sample and type.")
  }
  path <- file.path(data, out$ref)
  missing <- !file.exists(path) | dir.exists(path)
  if (any(missing)) .stopf("Manifest file(s) missing: %s", toString(out$ref[missing]))
  out$path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  if (anyDuplicated(out$path)) .stopf("A file appears more than once in the manifest.")
  out$size_bytes <- file.info(out$path)$size
  if (is.list(reference)) {
    for (key in intersect(names(reference), c("sequence_file", "annotation_file"))) {
      f <- reference[[key]]
      if (!is.character(f) || length(f) != 1L || is.na(f) || !file.exists(f) || dir.exists(f)) {
        .stopf("Reference '%s' must name an existing file.", key)
      }
      reference[[sub("_file$", "_md5", key)]] <- unname(tools::md5sum(f))
      reference[[key]] <- NULL
    }
  }
  structure(out, class = c("rsem_manifest", "data.frame"), reference = reference, run = run)
}

.manifest_samples <- function(manifest, type, optional = FALSE) {
  x <- manifest[manifest$type == type, c("sample_id", "ref", "path"), drop = FALSE]
  if (!nrow(x)) {
    if (optional) return(NULL)
    .stopf("The manifest has no '%s' files.", type)
  }
  missing <- !file.exists(x$path) | dir.exists(x$path)
  if (any(missing)) .stopf("Manifest file(s) missing: %s", toString(x$ref[missing]))
  x
}
